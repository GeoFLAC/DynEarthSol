#include <algorithm>
#include <array>
#include <cstdint>
#include <climits>
#include <cmath>
#include <limits>
#include <iostream>

#include "constants.hpp"
#include "parameters.hpp"
#include "mpi_simulation.hpp"
#include "matprops.hpp"
#include "utils.hpp"
#include "geometry.hpp"
#include "remesh-scratch.hpp"
#include "fields.hpp"
#include "hydraulics.hpp"
#include "bc.hpp"
#include "mesh.hpp"
#include "output.hpp"

#pragma acc routine seq
static inline double current_strain_rate_invariant(
    const Variables &var, int e)
{
#ifdef THREED
    double shpdx[NODES_PER_ELEM];
    double shpdy[NODES_PER_ELEM];
    double shpdz[NODES_PER_ELEM];
    get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
    double shpdx[NODES_PER_ELEM];
    double shpdz[NODES_PER_ELEM];
    get_local_shape_fn(var, e, shpdx, shpdz);
#endif
    ConstArrayIndirectAccessor v =
        var.vel->view_const((*var.connectivity)[e]);
    double strain_rate[NSTR] = {0.0};

    #pragma acc loop seq
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        strain_rate[0] += v[i][0] * shpdx[i];
#ifdef THREED
        strain_rate[1] += v[i][1] * shpdy[i];
        strain_rate[2] += v[i][2] * shpdz[i];
        strain_rate[3] +=
            0.5 * (v[i][0] * shpdy[i] + v[i][1] * shpdx[i]);
        strain_rate[4] +=
            0.5 * (v[i][0] * shpdz[i] + v[i][2] * shpdx[i]);
        strain_rate[5] +=
            0.5 * (v[i][1] * shpdz[i] + v[i][2] * shpdy[i]);
#else
        strain_rate[1] += v[i][1] * shpdz[i];
        strain_rate[2] +=
            0.5 * (v[i][0] * shpdz[i] + v[i][1] * shpdx[i]);
#endif
    }

    return second_invariant(strain_rate);
}

#pragma acc routine seq
static inline double mass_scaling_modulus(
    const Param& param, const MatProps& mat, int e)
{
    return (param.control.mass_scaling_reference_speed ==
            mass_scaling_speed_bulk) ?
        mat.bulkm(e) : mat.shearm(e);
}

/* Given two points, returns the distance^2 */
#pragma acc routine seq
template <typename T>
double dist2(T a, T b)
{
    double sum = 0;
    for (int i=0; i<NDIMS; ++i) {
        double d = b[i] - a[i];
        sum += d * d;
    }
    return sum;
}

template
double dist2<ConstArrayAccessor>(ConstArrayAccessor a, ConstArrayAccessor b);
template
double dist2<double*>(double *a, double *b);


/* Given four 3D points, returns the (signed) volume of the enclosed
   tetrahedron */
#pragma acc routine seq
static double tetrahedron_volume(ConstArrayAccessor d0,
                                 ConstArrayAccessor d1,
                                 ConstArrayAccessor d2,
                                 ConstArrayAccessor d3)
{
    double x01 = d0[0] - d1[0];
    double x12 = d1[0] - d2[0];
    double x23 = d2[0] - d3[0];

    double y01 = d0[1] - d1[1];
    double y12 = d1[1] - d2[1];
    double y23 = d2[1] - d3[1];

    double z01 = d0[2] - d1[2];
    double z12 = d1[2] - d2[2];
    double z23 = d2[2] - d3[2];

    return (x01*(y23*z12 - y12*z23) +
            x12*(y01*z23 - y23*z01) +
            x23*(y12*z01 - y01*z12)) / 6;
}

#pragma acc routine seq
static double triangle_area2d(ConstArrayAccessor a,
                            ConstArrayAccessor b,
                            ConstArrayAccessor c)
{
    double ab0, ab1, ac0, ac1;

    // ab: vector from a to b
    ab0 = b[0] - a[0];
    ab1 = b[1] - a[1];
    // ac: vector from a to c
    ac0 = c[0] - a[0];
    ac1 = c[1] - a[1];

    return std::fabs(ab0*ac1 - ab1*ac0) / 2;
}

/* Given two points, returns the area of the enclosed triangle */
#pragma acc routine seq
static double triangle_area(ConstArrayAccessor a,
                            ConstArrayAccessor b,
                            ConstArrayAccessor c)
{
    double ab0, ab1, ac0, ac1;

    // ab: vector from a to b
    ab0 = b[0] - a[0];
    ab1 = b[1] - a[1];
    // ac: vector from a to c
    ac0 = c[0] - a[0];
    ac1 = c[1] - a[1];

#ifndef THREED
    // area = norm(cross product of ab and ac) / 2
    return std::fabs(ab0*ac1 - ab1*ac0) / 2;
#else
    double ab2, ac2;
    ab2 = b[2] - a[2];
    ac2 = c[2] - a[2];

    // vector components of ab x ac
    double d0, d1, d2;
    d0 = ab1*ac2 - ab2*ac1;
    d1 = ab2*ac0 - ab0*ac2;
    d2 = ab0*ac1 - ab1*ac0;

    // area = norm(cross product of ab and ac) / 2
    return std::sqrt(d0*d0 + d1*d1 + d2*d2) / 2;
#endif
}

double compute_facet_measure(ConstArrayIndirectAccessor coord)
{
#ifdef THREED
    return triangle_area(coord[0], coord[1], coord[2]);
#else
    const double dx = coord[1][0] - coord[0][0];
    const double dz = coord[1][1] - coord[0][1];
    return std::sqrt(dx*dx + dz*dz);
#endif
}

// The horizontal extent of a top facet: its x length (2D) or x-y area in a box; with
// geometry_option 1, its extent across up at its middle.
double compute_area_facet(const Param &param, ConstArrayIndirectAccessor coord)
{
    ConstArrayAccessor a = coord[0];
    ConstArrayAccessor b = coord[1];

#ifndef THREED
    if (param.mesh.geometry_option == 0)
        return std::fabs(a[0]-b[0]);
#else
    ConstArrayAccessor c = coord[2];

    if (param.mesh.geometry_option == 0)
        return triangle_area2d(a, b, c);
#endif
    double middle[NDIMS] = {}, up[NDIMS], normal[NDIMS];
    for (int d = 0; d < NDIMS; ++d) {
        for (int i = 0; i < NODES_PER_FACET; ++i) middle[d] += coord[i][d];
        middle[d] /= NODES_PER_FACET;
    }
    up_direction(param, middle, up);
    facet_area_normal(coord, normal);
    double area = 0.0;
    for (int d = 0; d < NDIMS; ++d) area += normal[d] * up[d];
    return std::fabs(area);
}

double compute_volume(ConstArrayIndirectAccessor coord)
{
    ConstArrayAccessor a = coord[0];
    ConstArrayAccessor b = coord[1];
    ConstArrayAccessor c = coord[2];
#ifdef THREED
    ConstArrayAccessor d = coord[3];
    return tetrahedron_volume(a, b, c, d);
#else
    return triangle_area(a, b, c);
#endif
}

static void compute_volume(const array_t &coord, const conn_t &connectivity,
                           double_vec &volume, int nelem)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel for default(none)      \
        shared(coord, connectivity, volume) firstprivate(nelem)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(nelem)
    for (int e=0; e<nelem; ++e)
        volume[e] = compute_volume(coord.view_const(connectivity[e]));
}

void compute_volume(const array_t &coord, const conn_t &connectivity,
                    double_vec &volume)
{
    compute_volume(coord, connectivity, volume, int(volume.size()));
}

void barycentric_point(const Variables &var, int e, const double *w, double x[NDIMS])
{
    ConstConnAccessor conn = (*var.connectivity)[e];
    for (int d = 0; d < NDIMS; ++d) {
        x[d] = 0;
        for (int k = 0; k < NODES_PER_ELEM; ++k) x[d] += w[k] * (*var.coord)[conn[k]][d];
    }
}

void update_element_volumes(Variables &var)
{
    std::swap(var.volume, var.volume_old);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Volume, var)) return;
#endif
    compute_volume(*var.coord, *var.connectivity, *var.volume, mpi_element_end(var));
}

void compute_dvoldt(const Variables &var, double_vec &dvoldt, double_vec &etmp)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Dvoldt, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);
    /* dvoldt is the volumetric strain rate, weighted by the element volume,
     * lumped onto the nodes.
     */
//    std::fill_n(dvoldt.begin(), var.nnode, 0);

#ifndef ACC
    #pragma omp parallel for default(none)      \
        shared(var, etmp) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee;e++) {
        ConstTensorAccessor strain_rate = (*var.strain_rate)[e];
        // TODO: try another definition:
        // dj = (volume[e] - volume_old[e]) / volume_old[e] / dt
        double dj = trace(strain_rate);
        etmp[e] = dj * (*var.volume)[e];
    }

    mpi_sync(var, etmp, MpiEntity::Element);

#ifndef ACC
    #pragma omp parallel for default(none)      \
        shared(var,dvoldt,etmp) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int n=mpi_nb; n<mpi_ne;n++) {
        const int npatch = var.support.size(n);
        const int* patch = var.support.patch(n);
        double acc = 0.;
        for (int i=0; i<npatch; ++i)
            acc += etmp[patch[i]];
        dvoldt[n] = acc / (*var.volume_n)[n];
    }

    // std::cout << "dvoldt:\n";
    // print(std::cout, dvoldt);
    // std::cout << "\n";
}


void compute_edvoldt(const Variables &var, double_vec &dvoldt,
                     double_vec &edvoldt)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Edvoldt, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);
    /* edvoldt is the averaged (i.e. smoothed) dvoldt on the element.
     * It is used in update_stress() to prevent mesh locking.
     */

#ifndef ACC
    #pragma omp parallel for default(none)      \
        shared(var, dvoldt, edvoldt) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double dj = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            int n = conn[i];
            dj += dvoldt[n];
        }
        edvoldt[e] = dj / NODES_PER_ELEM;
    }
    // std::cout << "edvoldt:\n";
    // print(std::cout, edvoldt);
    // std::cout << "\n";
}


// Put both mean-stress increments on the in-plane scale for a mixed stencil.
#pragma acc routine seq
static double nmd_pressure_increment(const Variables &var, int e, bool mixed_trace)
{
    const double dp = (*var.dpressure)[e];
    return mixed_trace && hydraulic_element(*var.mat, e) ? dp * (double(NDIMS) / (NDIMS + 1)) : dp;
}

void NMD_stress(const Variables &var, tensor_t& stress, double_vec &dp_nd, double_vec &etmp,
                double_vec *stressyy, bool porous_only)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Nmd, var, stressyy ? 1 + porous_only : 0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);
    const bool mixed_trace = stressyy && porous_only && var.mat->has_nonporous_material;

    PROFILE_RANGE(__FUNCTION__);
    // dp_nd is the pressure change, weighted by the element volume,
    // lumped onto the nodes.

#ifndef ACC
    #pragma omp parallel for default(none) shared(var,etmp) firstprivate(mpi_eb,mpi_ee,mixed_trace)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mixed_trace)
    for (int e=mpi_eb; e<mpi_ee;e++) {
        etmp[e] = nmd_pressure_increment(var, e, mixed_trace) * (*var.volume)[e];
    }

    mpi_sync(var, etmp, MpiEntity::Element);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var,dp_nd,etmp) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int n=mpi_nb; n<mpi_ne;n++) {
        const int npatch = var.support.size(n);
        const int* patch = var.support.patch(n);
        double acc = 0;
        for (int i=0; i<npatch; ++i)
            acc += etmp[patch[i]];
        dp_nd[n] = acc / (*var.volume_n)[n];
    }

    // dp_el is the averaged (i.e. smoothed) dp_nd on the element.
    mpi_sync(var, dp_nd, MpiEntity::Node);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, dp_nd, stress, stressyy) \
        firstprivate(mpi_eb,mpi_ee,porous_only,mixed_trace)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        firstprivate(mpi_eb,mpi_ee,porous_only,mixed_trace)
    for (int e=mpi_eb; e<mpi_ee; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double dp = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            int n = conn[i];
            dp += dp_nd[n];
        }
        double dp_el = dp / NODES_PER_ELEM;

        TensorAccessor s = stress[e];
        const double dp_orig = nmd_pressure_increment(var, e, mixed_trace);
        const bool use_stressyy = stressyy && (!porous_only || hydraulic_element(*var.mat, e));
        const double ddp = (dp_el - dp_orig) / (stressyy && !mixed_trace ? NDIMS + 1 : NDIMS);
        for (int i=0; i<NDIMS; ++i)
            s[i] += ddp;
        if (use_stressyy) (*stressyy)[e] += ddp;
    }

}

// ============================================================
// SPR (Superconvergent Patch Recovery) stress computation
// ============================================================

// Fit a linear polynomial sigma*(dx, dy) = a0 + a1*dx + a2*dy to the stress
// values at element centroids in a node's patch, using RELATIVE coordinates
// (centroid of the patch's element centroids as origin).  Evaluate at the
// node's relative coordinates.
//
// Use relative coordinates to lower the matrix condition number
// and prevent numerical precision loss in double precision.
//
// Returns true if the Cramer solve succeeded; false if degenerate (fallback).
#pragma acc routine seq
static bool spr_solve_centered(const double A[3][3], const double b[3],
                               const double dxi, const double dyi,
                               double &result)
{
    const double M00 = A[1][1]*A[2][2] - A[1][2]*A[1][2];
    const double M01 = A[0][1]*A[2][2] - A[1][2]*A[0][2];
    const double M02 = A[0][1]*A[1][2] - A[1][1]*A[0][2];
    const double det = A[0][0]*M00 - A[0][1]*M01 + A[0][2]*M02;

    // Scale-adaptive singularity threshold: A[1][1] ~ Σdx², A[2][2] ~ Σdz²
    // both O(h²) with patch-relative coords — well-conditioned.
    const double scale = A[0][0] * (A[1][1] > A[2][2] ? A[1][1] : A[2][2]);
    if (scale == 0.0 || fabs(det) < 1e-6 * scale)
        return false;

    const double inv_det = 1.0 / det;

    const double a0 = inv_det * (
          b[0]    * M00
        - A[0][1] * (b[1]*A[2][2] - A[1][2]*b[2])
        + A[0][2] * (b[1]*A[1][2] - A[1][1]*b[2]));

    const double a1 = inv_det * (
          A[0][0] * (b[1]*A[2][2] - A[1][2]*b[2])
        - b[0]    * M01
        + A[0][2] * (A[0][1]*b[2] - b[1]*A[0][2]));

    const double a2 = inv_det * (
          A[0][0] * (A[1][1]*b[2] - b[1]*A[1][2])
        - A[0][1] * (A[0][1]*b[2] - b[1]*A[0][2])
        + b[0]    * M02);

    result = a0 + a1*dxi + a2*dyi;
    return true;
}

#ifdef THREED
// Fit linear polynomial sigma*(dx,dy,dz) = a0 + a1*dx + a2*dy + a3*dz to element
// centroid values in the patch.  Uses Gaussian elimination with partial pivoting
// on the 4×4 normal system.  Returns true on success; false if the patch is
// degenerate (fewer than 4 independent directions → fallback).
#if !defined(ACC) || !defined(USEMPI)
#pragma acc routine seq
#endif
static bool spr_solve_centered_3d(const double A[4][4], const double b[4],
                                   const double dxi, const double dyi, const double dzi,
                                   double &result)
{
    // Per-column ∞-norms of the original A, used as per-step singularity thresholds.
    // Column 0 scale ~ n (count); columns 1–3 scale ~ n·h² (patch-relative coords).
    double col_scale[4] = {};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            const double v = fabs(A[i][j]);
            if (v > col_scale[j]) col_scale[j] = v;
        }
    if (col_scale[0] == 0.0) return false;

    // Augmented system [A | b]
    double M[4][5];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) M[i][j] = A[i][j];
        M[i][4] = b[i];
    }

    for (int col = 0; col < 4; ++col) {
        int pivot_row = col;
        double pval = fabs(M[col][col]);
        for (int row = col+1; row < 4; ++row) {
            const double v = fabs(M[row][col]);
            if (v > pval) { pval = v; pivot_row = row; }
        }
        // col_scale[col]==0 means that entire column of A was zero (degenerate patch,
        // e.g. all centroids at the same depth) → rank-deficient → fall back.
        if (col_scale[col] == 0.0 || pval < 1e-6 * col_scale[col]) return false;

        if (pivot_row != col)
            for (int j = 0; j <= 4; ++j) {
                double tmp = M[col][j]; M[col][j] = M[pivot_row][j]; M[pivot_row][j] = tmp;
            }

        const double inv_pivot = 1.0 / M[col][col];
        for (int row = col+1; row < 4; ++row) {
            const double factor = M[row][col] * inv_pivot;
            for (int j = col; j <= 4; ++j) M[row][j] -= factor * M[col][j];
        }
    }

    double x[4];
    for (int i = 3; i >= 0; --i) {
        double s = M[i][4];
        for (int j = i+1; j < 4; ++j) s -= M[i][j] * x[j];
        x[i] = s / M[i][i];
    }

    result = x[0] + x[1]*dxi + x[2]*dyi + x[3]*dzi;
    return true;
}
#endif // THREED

// Volume-weighted average of element stress values in the patch.
// Used as fallback when the SPR normal matrix is near-singular, and as a
// clamp range for the polynomial result to prevent out-of-range extrapolation.
#pragma acc routine seq
static double spr_volume_weighted_avg_strided(const int npatch, const int* patch, 
                                              const double_vec &elem_volume, 
                                              const double* ptr, 
                                              int stride) 
{
    double sum_w = 0.0, sum_ws = 0.0;
    for (int jp = 0; jp < npatch; ++jp) {
        int e = patch[jp];
        double w = elem_volume[e];
        sum_ws += w * ptr[e * stride]; 
        sum_w  += w;
    }
    return (sum_w > 0.0) ? sum_ws / sum_w : 0.0;
}

// # of max spr fields, 4 for 2D, 6 for 3D
#define MAX_SPR_FIELDS (NDIMS*2)

// Compute SPR nodal values
static void spr_fused_fields(const Variables &var, 
                             const double* const in_ptrs[], const int in_strides[],
                             double* const out_ptrs[], const int out_strides[], 
                             int num_fields)
{
#ifdef USEMPI
    // SPR is centralized mesh-management work in the MPI backend. Complete
    // global GPU producers before the CPU fit; compact timestep arrays remain
    // on their devices until the collect/remesh/repartition transition.
    #pragma acc wait
#endif
    PROFILE_RANGE_DETAIL(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, in_ptrs, in_strides, out_ptrs, \
                out_strides, num_fields)
#endif
#if !defined(ACC) || !defined(USEMPI)
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async copyin(in_ptrs[0:num_fields], \
                in_strides[0:num_fields], out_ptrs[0:num_fields], out_strides[0:num_fields])
#endif
    for (int i = 0; i < var.nnode; ++i) {
        const int npatch = var.support.size(i);

        double smin[MAX_SPR_FIELDS], smax[MAX_SPR_FIELDS];
        const int* patch = var.support.patch(i);
        const int e0 = patch[0];
        
#if !defined(ACC) || !defined(USEMPI)
        #pragma acc loop seq
#endif
        for (int f = 0; f < num_fields; ++f) {
            smin[f] = smax[f] = in_ptrs[f][e0 * in_strides[f]];
        }

        double x0 = 0.0, y0 = 0.0;
#ifdef THREED
        double z0 = 0.0;
#endif

        // calculate patch centroid (x0, y0, z0) and field value extrema (smin, smax) for clamping
#if !defined(ACC) || !defined(USEMPI)
        #pragma acc loop seq
#endif
        for (int jp = 0; jp < npatch; ++jp) {
            const int e = patch[jp];
            ConstArrayIndirectAccessor ck = var.coord->view_const((*var.connectivity)[e]);
            double cx = 0.0, cy = 0.0;
#ifdef THREED
            double cz = 0.0;
#endif
#if !defined(ACC) || !defined(USEMPI)
        #pragma acc loop seq
#endif
            for (int k = 0; k < NODES_PER_ELEM; ++k) {
                cx += ck[k][0];
                cy += ck[k][1];
#ifdef THREED
                cz += ck[k][2];
#endif
            }
            cx /= NODES_PER_ELEM;
            cy /= NODES_PER_ELEM;
            x0 += cx;
            y0 += cy;
#ifdef THREED
            cz /= NODES_PER_ELEM;
            z0 += cz;
#endif

#if !defined(ACC) || !defined(USEMPI)
        #pragma acc loop seq
#endif
            for (int f = 0; f < num_fields; ++f) {
                double s = in_ptrs[f][e * in_strides[f]]; // use Stride
                if (s < smin[f]) smin[f] = s;
                if (s > smax[f]) smax[f] = s;
            }
        }
        x0 /= npatch; y0 /= npatch;
#ifdef THREED
        z0 /= npatch;
#endif
        double A[NODES_PER_ELEM][NODES_PER_ELEM] = {};
        double b_vec[MAX_SPR_FIELDS][NODES_PER_ELEM] = {};

        // build A and b_vec for all fields in the patch, 
        // with shared loops and Stride-aware access
#if !defined(ACC) || !defined(USEMPI)
        #pragma acc loop seq
#endif
        for (int jp = 0; jp < npatch; ++jp) {
            const int e = patch[jp];
            ConstArrayIndirectAccessor ck = var.coord->view_const((*var.connectivity)[e]);
            double cx = 0.0, cy = 0.0;
#ifdef THREED
            double cz = 0.0;
#endif
#if !defined(ACC) || !defined(USEMPI)
        #pragma acc loop seq
#endif
            for (int k = 0; k < NODES_PER_ELEM; ++k) {
                cx += ck[k][0];
                cy += ck[k][1];
#ifdef THREED
                cz += ck[k][2];
#endif
            }
            cx /= NODES_PER_ELEM;
            cy /= NODES_PER_ELEM;
#ifdef THREED
            cz /= NODES_PER_ELEM;
#endif

            const double dx = cx - x0;
            const double dy = cy - y0;
#ifdef THREED
            const double dz = cz - z0;
#endif

            A[0][0] += 1.0;
            A[0][1] += dx;    A[1][0] = A[0][1];
            A[0][2] += dy;    A[2][0] = A[0][2];
            A[1][1] += dx*dx;
            A[1][2] += dx*dy; A[2][1] = A[1][2];
            A[2][2] += dy*dy;
#ifdef THREED
            A[0][3] += dz;    A[3][0] = A[0][3];
            A[1][3] += dx*dz; A[3][1] = A[1][3];
            A[2][3] += dy*dz; A[3][2] = A[2][3];
            A[3][3] += dz*dz;
#endif

#if !defined(ACC) || !defined(USEMPI)
        #pragma acc loop seq
#endif
            for (int f = 0; f < num_fields; ++f) {
                double s = in_ptrs[f][e * in_strides[f]]; // use Stride
                b_vec[f][0] += s;
                b_vec[f][1] += dx * s;
                b_vec[f][2] += dy * s;
#ifdef THREED
                b_vec[f][3] += dz * s;
#endif
            }
        }

        const ConstArrayAccessor ci = (*var.coord)[i];
        const double dxi = ci[0] - x0;
        const double dyi = ci[1] - y0;
#ifdef THREED
        const double dzi = ci[2] - z0;
#endif

        // solve A for all fields in the patch, with fallback and clamping
#if !defined(ACC) || !defined(USEMPI)
        #pragma acc loop seq
#endif
        for (int f = 0; f < num_fields; ++f) {
            double temp_val;

#ifdef THREED
            bool solve_success = spr_solve_centered_3d(A, b_vec[f], dxi, dyi, dzi, temp_val);
#else
            bool solve_success = spr_solve_centered(A, b_vec[f], dxi, dyi, temp_val);
#endif

            temp_val = solve_success ?
                fmax(smin[f], fmin(smax[f], temp_val)) :
                // if the matrix is degenerate, the polynomial fit is unreliable. 
                // Fall back to volume-weighted average, which is stable but less accurate. 
                // The clamping range is still valid since it's based on the patch values.
                spr_volume_weighted_avg_strided(var.support.size(i), var.support.patch(i),
                                                *var.volume, in_ptrs[f], in_strides[f]);

            out_ptrs[f][i * out_strides[f]] = temp_val;
        }
    }
}

#ifndef THREED
// The periodic grid has an odd number of samples and stores no duplicate endpoint.
static void attenuate_periodic_profile(const double_vec &samples, double period, double dmax,
                                       int nd, double_vec &heff)
{
    const int n = samples.size(), nmodes = n / 2 + 1;
    const double angle = 2 * M_PI / n, k0 = 2 * M_PI / period;
    double_vec c_mode((size_t)nmodes * nd), s_mode((size_t)nmodes * nd);
    #pragma omp parallel default(none) shared(samples, c_mode, s_mode, heff) \
        firstprivate(n, nmodes, angle, k0, dmax, nd)
    {
        #pragma omp for
        for (int m = 0; m < nmodes; ++m) {
            double c = 0.0, s = 0.0;
            for (int i = 0; i < n; ++i) {
                const double phase = angle * m * i;
                c += samples[i] * std::cos(phase);
                s += samples[i] * std::sin(phase);
            }
            const double weight = (m == 0 ? 1.0 : 2.0) / n;
            for (int j = 0; j < nd; ++j) {
                const double u = double(j) / (nd - 1);
                const double w = weight * std::exp(-k0 * m * (dmax * u * u));
                c_mode[(size_t)m * nd + j] = w * c;
                s_mode[(size_t)m * nd + j] = w * s;
            }
        }
        #pragma omp for
        for (int i = 0; i < n; ++i) {
            double *row = &heff[(size_t)i * nd];
            for (int m = 0; m < nmodes; ++m) {
                const double phase = angle * m * i;
                const double c = std::cos(phase), s = std::sin(phase);
                for (int j = 0; j < nd; ++j)
                    row[j] += c * c_mode[(size_t)m * nd + j] + s * s_mode[(size_t)m * nd + j];
            }
        }
    }
}
#endif

void SurfaceTopo::build(const Param& param, const Variables& var, bool elev_only)
{
    on = false;
    atten = false;
    x.clear();
    z.clear();
    heff.clear();
    mg = ndg = 0;
#ifdef THREED
    mgy = 0;
    gh.clear();
    // A full shell's closed top has no flat frame to grid: its users take the fixed datum, the
    // sphere at mesh.outer_radius (zeff measures the elevation from rchunk).
    if (is_full_shell(param.mesh)) {
        rchunk = top_radius(param);
        return;
    }
#endif
#ifndef THREED
    radius = top_radius(param);
    mid_angle = middle_angle(param);
    const bool wrap = is_full_annulus(param.mesh);
    periodic = wrap;
    const bool open_sector = radius > 0 && !wrap;
    const SurfaceInfo& surf = var.surfinfo;
    const int_vec& top = open_sector ? *surf.top_nodes : *var.bnodes[iboundz1];
    const int ntop = top.size();
    if (ntop < 2) return;
    x.resize(ntop);
    z.resize(ntop);
    if (open_sector) {
        // Follow the top from end to end, reversing the oriented boundary facets
        // for increasing angle. Put the chart's cut in the current gap.
        const char *invalid = "A spherical sector's top profile needs a single arc of increasing angle.";
        int_vec next(ntop, -1);
        std::vector<bool> has_previous(ntop, false);
        for (int i = 0; i < surf.etop; ++i) {
            ConstSegmentAccessor edge = (*surf.elem_and_nodes)[i];
            const int a = edge[1], b = edge[0];
            if (next[a] >= 0 || has_previous[b]) die(EXIT_MESH_QUALITY, invalid);
            next[a] = b;
            has_previous[b] = true;
        }
        const int start = std::find(has_previous.begin(), has_previous.end(), false) - has_previous.begin();
        const int end = std::find(next.begin(), next.end(), -1) - next.begin();
        if (start == ntop || end == ntop) die(EXIT_MESH_QUALITY, invalid);
        const array_t& coord = *var.coord;
        ConstArrayAccessor a = coord[top[start]], b = coord[top[end]];
        double span = radial_edge_angle(a, b);
        if (span < 0) span += 2 * M_PI;
        if (span == 0) die(EXIT_MESH_QUALITY, invalid);
        mid_angle = std::atan2(a[0], a[1]) + 0.5 * span;
        int n = start;
        for (int i = 0; i < ntop; ++i) {
            if (n < 0) die(EXIT_MESH_QUALITY, invalid);
            ConstArrayAccessor q = coord[top[n]];
            const double p[NDIMS] = {q[0], q[1]};
            x[i] = along(p);
            z[i] = elevation(radius, p);
            if (i > 0 && x[i] <= x[i-1]) die(EXIT_MESH_QUALITY, invalid);
            n = next[n];
        }
        if (n != -1) die(EXIT_MESH_QUALITY, invalid);
    } else {
        // Sort the box by x and the annulus by angle.
        int_vec order(ntop);
        for (int i = 0; i < ntop; ++i) {
            order[i] = i;
            x[i] = along_surface(param, (*var.coord)[top[i]]);
        }
        std::sort(order.begin(), order.end(), [&](int a, int b) { return x[a] < x[b]; });
        for (int i = 0; i < ntop; ++i) {
            const int n = top[order[i]];
            x[i] = along_surface(param, (*var.coord)[n]);
            z[i] = elevation(param, (*var.coord)[n]);
        }
    }
    // A full annulus has no ends: each end also gets the node one circumference beyond it, so
    // the profile runs on across angle_min.
    if (wrap) {
        const double period = 2 * M_PI * radius;
        x.insert(x.begin(), x.back() - period);
        z.insert(z.begin(), z.back());
        x.push_back(x[1] + period);
        z.push_back(z[1]);
    }
    on = true;

    if (elev_only) return;

    // Attenuation table: resample z_surf onto a uniform grid (Nyquist for the
    // surface nodes, capped). Open profiles take a DCT-I cosine series,
    //     h_eff(x_i, d_j) = sum_m w_m a_m e^{-k_m d_j} cos(k_m (x_i - x0))
    // (w halves the end modes -- the DCT-I inverse convention). Cost ~ mg^2*ndg
    // multiply-adds once per build; queries are O(1) bilinear lookups. A full
    // annulus uses both sine and cosine modes at its circumference.
    //
    // Grid count M: the DCT-I is evaluated directly (no FFT), so M carries no
    // radix or power-of-two constraint -- it only trades surface resolution
    // against the O(M^2 * ND) build cost, and the two bounds below are that
    // trade, not properties of the transform:
    //   NG_MIN -- floor for the bilinearly-queried grid. A surface with few nodes
    //     needs no modes beyond its own Nyquist count, but the floor costs < 1 %
    //     of the cap and keeps queries off a coarse staircase.
    //   NG_MAX -- cost bound. At Nyquist a 10^4-node surface would ask for
    //     M ~ 2*10^4, i.e. O(10^10) flops at every remesh. Truncating the series
    //     there is benign at depth: a dropped mode m > M-1 carries
    //     e^{-pi m d / Lg}, so it only survives in a boundary layer of order
    //     Lg/(pi*M) below the surface, and at or above the surface (d <= 0)
    //     zeff() bypasses the table for the exact profile, keeping the
    //     free-surface pin exact. Aliasing is the part that is NOT benign --
    //     point-sampling relief finer than the grid folds it onto low-k modes,
    //     which never attenuate, so the h_eff error stops decaying with depth --
    //     hence the cell average once the cap bites. Against a 4x-Nyquist
    //     reference on a +-10 km sawtooth at ntop = 193 (M_nyquist 385, capped to
    //     257) it removes a 0.4 m (13 kPa) floor below 10 km depth, and costs a
    //     ~3x smoother h_eff for d under one grid spacing -- shallower than the
    //     first element centroid, and d <= 0 does not use the table at all.
    //     That floor is in the REFERENCE, not directly in the stress: an element
    //     the remesh leaves unchanged cancels it either way, because Step C' of
    //     spr_node_to_elem subtracts the reference it recorded rather than
    //     re-evaluating it, so only remeshed elements see the difference.
    if (ntop < 3) return;                       // no meaningful profile: stay columnar
    Lg = wrap ? 2 * M_PI * radius : x.back() - x.front();
    x0g = wrap ? -0.5 * Lg : x.front();
    if (Lg <= 0.0) return;
    const int NG_MIN = 65;                      // ~0.3 Mflop with ND below
    const int NG_MAX = 257;                     // ~4.3 Mflop with ND below
    // Depth rows, sqrt-spaced so they crowd the surface where the high-k modes
    // die. Cost is only linear in ND, so this one is untuned -- cheap to raise.
    const int ND = 65;
    const int intervals = wrap ? ntop : ntop - 1;
    const bool antialias = intervals > (NG_MAX - 1) / 2;
    const int M = antialias ? NG_MAX : std::max(NG_MIN, 2 * intervals + 1);
    double_vec s(M);
    double hmax = 0.0;
    // Cell-average only where the cap made the grid coarser than the nodes:
    // at or above Nyquist there is nothing to alias, and point sampling keeps
    // the reference field of every such mesh unchanged. Where it does average,
    // hmax -- and so dmax, the table's depth extent -- follows the resampled
    // profile rather than the node maximum.
    const int cells = wrap ? M : M - 1;
    const double dxg = Lg / cells;
    if (wrap) x0g += 0.5 * dxg;  // periodic samples sit at full-cell centres
    // The members and member calls this loop needs, reached through locals instead of the
    // implicit this. nvc++ answers a class member inside default(none) by ignoring the
    // clause outright ("ignoring default(none): class member has been declared SHARED"),
    // which silently stops it checking the whole region; g++ accepts it and says nothing.
    // Naming everything keeps the clause doing its job on both.
    const double x0 = x0g, L = Lg;
    const SurfaceTopo& topo = *this;
    #pragma omp parallel for default(none) \
        shared(s, topo) firstprivate(M, dxg, antialias, x0, L, cells, wrap) reduction(max:hmax)
    for (int i = 0; i < M; ++i) {
        const double xi = x0 + L * i / cells;
        if (antialias) {
            const double a = xi - 0.5 * dxg, b = xi + 0.5 * dxg;
            // Open profiles have half cells at the endpoints.
            s[i] = wrap ? topo.elev_avg(a, b) :
                          topo.elev_avg(std::max(a, x0), std::min(b, x0 + L));
        }
        else {
            s[i] = topo.elev_at(xi);
        }
        hmax = std::max(hmax, std::abs(s[i]));
    }
    dmax = param.mesh.zlength + hmax;           // deepest element depth below any surface
    mg = M;
    ndg = ND;
    heff.assign((size_t)M * ND, 0.0);
    if (wrap) {
        attenuate_periodic_profile(s, Lg, dmax, ndg, heff);
        atten = true;
        return;
    }
    const double pn = M_PI / (M - 1);
    double_vec a(M);
    // cos(pi m i/(M-1)) for every (point, mode), stored point-major: the table below
    // walks the modes of one point, and the cosines are not symmetric to the last
    // bit ((pn*m)*i vs (pn*i)*m), so the layout has to match the traversal rather
    // than transposing the indices at the read.
    double_vec cmiT((size_t)M * M);
    double_vec am((size_t)M * ND);              // mode amplitude at each depth
    // Thread the host transform over independent outputs and preserve the
    // order of each sum, so the table matches a serial build at opt=2; opt=3
    // adds -ffast-math, which lets the compiler reassociate the sum.
    // Members reach the OpenMP region through this.
    #pragma omp parallel default(none) \
        shared(s, a, am, cmiT) firstprivate(M, ND, pn)
    {
        // DCT-I forward: a_m = 2/(M-1) * sum''_i s_i cos(pi m i/(M-1))  (half ends)
        #pragma omp for
        for (int m = 0; m < M; ++m) {
            double sum = 0.5 * (s[0] + ((m % 2) ? -s[M-1] : s[M-1]));
            for (int i = 1; i < M - 1; ++i)
                sum += s[i] * std::cos(pn * m * i);
            a[m] = 2.0 * sum / (M - 1);
        }
        #pragma omp for
        for (int i = 0; i < M; ++i) {
            for (int m = 0; m < M; ++m)
                cmiT[(size_t)i * M + m] = std::cos(pn * m * i);
        }
        // e^{-k_m d_j}, folded together with the DCT-I end weights
        #pragma omp for
        for (int m = 0; m < M; ++m) {
            const double w = (m == 0 || m == M - 1) ? 0.5 : 1.0;
            for (int j = 0; j < ND; ++j) {
                const double u = double(j) / (ND - 1);
                const double d = dmax * u * u;
                am[(size_t)m * ND + j] = w * a[m] * std::exp(-(M_PI * m / Lg) * d);
            }
        }
        #pragma omp for
        for (int i = 0; i < M; ++i) {
            double* row = &heff[(size_t)i * ND];
            const double* crow = &cmiT[(size_t)i * M];
            for (int m = 0; m < M; ++m) {
                const double c = crow[m];
                const double* amr = &am[(size_t)m * ND];
                for (int j = 0; j < ND; ++j) {
                    if (std::abs(amr[j]) < 1e-30) continue;  // mode decayed at this depth
                    row[j] += amr[j] * c;
                }
            }
        }
    }
    atten = true;
#else  // THREED
    // ----------------------------------------------------------------
    // 3-D: rasterize the triangulated top boundary onto a uniform (x,y)
    // grid, then tabulate the attenuated load via a separable 2-D DCT-I
    // with kernel e^{-|k| d}, |k| = pi*sqrt((m/Lx)^2 + (n/Ly)^2). Same
    // lifecycle as 2-D: derived data, rebuilt from the current mesh on
    // every build.
    // ----------------------------------------------------------------
    rchunk = top_radius(param);
    lonlat = (rchunk > 0 && param.mesh.chunk_option == 0);
    if (rchunk > 0) chunk_frame(param.mesh, cen, xax, yax);
    lonc = 0.5 * (param.mesh.lon_min + param.mesh.lon_max) * DEG2RAD;
    latc = 0.5 * (param.mesh.lat_min + param.mesh.lat_max) * DEG2RAD;
    coslatc = std::cos(latc);
    const int_vec& top = *var.bnodes[iboundz1];
    if (top.size() < 3) return;
    const std::vector< std::pair<int,int> >& facets = *var.bfacets[iboundz1];
    const int nfacet = facets.size();
    if (nfacet < 1) return;

    double xmin = std::numeric_limits<double>::max(), xmax = -xmin;
    double ymin = xmin, ymax = -xmin;
    for (std::size_t i = 0; i < top.size(); ++i) {
        double q[NDIMS], xi, yi;
        for (int d = 0; d < NDIMS; ++d) q[d] = (*var.coord)[top[i]][d];
        uv(q, xi, yi);
        xmin = std::min(xmin, xi); xmax = std::max(xmax, xi);
        ymin = std::min(ymin, yi); ymax = std::max(ymax, yi);
    }
    x0g = xmin; Lg  = xmax - xmin;
    y0g = ymin; Lyg = ymax - ymin;
    if (Lg <= 0.0 || Lyg <= 0.0) return;

    // Grid count ~ Nyquist for the surface-node spacing (ntop ~ nside^2), capped.
    // Same trade as in 2-D above -- the separable DCT-I needs no particular M, the
    // bounds are a cost window -- but here the table costs O(M^3 * ND), so the cap
    // is much tighter: 97^3 * 65 ~ 6e7 multiply-adds per remesh (2-D: ~4e6). The
    // caveat at the cap is also the same, minus the cure: a surface finer than the
    // grid is point-sampled by the rasterization below, so its short-wavelength
    // relief aliases onto low-k modes. The 2-D cell average has no cheap
    // triangle-rasterizing analogue, so 3-D keeps point sampling; if this ever
    // matters, accumulate area-weighted facet means per cell instead.
    const int NG_MIN = 33;                      // ~2 Mflop with ND below
    const int NG_MAX = 97;                      // ~6e7 flop with ND below
    int M = 2 * (int)std::ceil(std::sqrt((double)top.size())) + 1;
    if (M < NG_MIN) M = NG_MIN;
    if (M > NG_MAX) M = NG_MAX;
    mg = M; mgy = M;
    const double dxg = Lg / (M - 1), dyg = Lyg / (M - 1);
    const double qnan = std::numeric_limits<double>::quiet_NaN();
    gh.assign((size_t)M * M, qnan);
    // Facets sharing an edge can both cover a grid point, since the barycentric test
    // carries a tolerance, so the value left there is whichever facet wrote it last:
    // an order-dependent result, and the reason this rasterization stays serial.
    for (int fi = 0; fi < nfacet; ++fi) {
        const int e = facets[fi].first;
        const int f = facets[fi].second;
        double px[NODES_PER_FACET], py[NODES_PER_FACET], pz[NODES_PER_FACET];
        for (int k = 0; k < NODES_PER_FACET; ++k) {
            const int n = (*var.connectivity)[e][NODE_OF_FACET[f][k]];
            double q[NDIMS];
            for (int d = 0; d < NDIMS; ++d) q[d] = (*var.coord)[n][d];
            uv(q, px[k], py[k]);
            pz[k] = elevation(rchunk, q);
        }
        const double det = (px[1]-px[0])*(py[2]-py[0]) - (px[2]-px[0])*(py[1]-py[0]);
        if (std::abs(det) < 1e-12 * dxg * dyg) continue;    // degenerate in xy projection
        int i0 = (int)std::ceil ((std::min({px[0], px[1], px[2]}) - x0g) / dxg - 1e-9);
        int i1 = (int)std::floor((std::max({px[0], px[1], px[2]}) - x0g) / dxg + 1e-9);
        int j0 = (int)std::ceil ((std::min({py[0], py[1], py[2]}) - y0g) / dyg - 1e-9);
        int j1 = (int)std::floor((std::max({py[0], py[1], py[2]}) - y0g) / dyg + 1e-9);
        i0 = std::max(i0, 0); i1 = std::min(i1, M - 1);
        j0 = std::max(j0, 0); j1 = std::min(j1, M - 1);
        const double inv_det = 1.0 / det;
        for (int gi = i0; gi <= i1; ++gi) {
            for (int gj = j0; gj <= j1; ++gj) {
                const double qx = x0g + gi * dxg - px[0];
                const double qy = y0g + gj * dyg - py[0];
                const double l1 = (qx*(py[2]-py[0]) - qy*(px[2]-px[0])) * inv_det;
                const double l2 = (qy*(px[1]-px[0]) - qx*(py[1]-py[0])) * inv_det;
                const double l0 = 1.0 - l1 - l2;
                if (l0 < -1e-6 || l1 < -1e-6 || l2 < -1e-6) continue;
                gh[(size_t)gi * M + gj] = l0*pz[0] + l1*pz[1] + l2*pz[2];
            }
        }
    }
    // Fill grid points the rasterization missed (hull-edge roundoff): nearest valid
    // value along each row, then along each column for fully-missed rows.
    for (int gi = 0; gi < M; ++gi) {
        double last = qnan;
        for (int gj = 0; gj < M; ++gj) {
            double& v = gh[(size_t)gi * M + gj];
            if (v == v) last = v; else if (last == last) v = last;
        }
        last = qnan;
        for (int gj = M - 1; gj >= 0; --gj) {
            double& v = gh[(size_t)gi * M + gj];
            if (v == v) last = v; else if (last == last) v = last;
        }
    }
    for (int gj = 0; gj < M; ++gj) {
        double last = qnan;
        for (int gi = 0; gi < M; ++gi) {
            double& v = gh[(size_t)gi * M + gj];
            if (v == v) last = v; else if (last == last) v = last;
        }
        last = qnan;
        for (int gi = M - 1; gi >= 0; --gi) {
            double& v = gh[(size_t)gi * M + gj];
            if (v == v) last = v; else if (last == last) v = last;
        }
    }
    double hmax = 0.0;
    for (std::size_t i = 0; i < gh.size(); ++i) {
        if (gh[i] != gh[i]) { gh.clear(); return; }   // no surface data at all: stay off
        hmax = std::max(hmax, std::abs(gh[i]));
    }
    on = true;

    if (elev_only) return;

    // --- separable 2-D DCT-I attenuation table h_eff(x_i, y_j, d_l) ---
    // forward: A[m][n] = (2/(M-1))^2 sum''_i sum''_j gh[i][j] cos(pn m i) cos(pn n j)
    // (sum'' = half-weight end samples; square grid so one cos table serves both axes)
    // Then, at each tabulated depth, attenuate every mode by e^{-|k| d} and run the
    // inverse back to (x, y) as two cosine passes: over n into U, then over m into
    // the table. Cost is O(M^3) for the forward pair, O(M^3 * ND) for the inverse.
    //
    // Each host loop partitions independent outputs and preserves the
    // order of each inner sum, so the table matches a serial build at opt=2,
    // as in the 2-D branch.
    const double pn = M_PI / (M - 1);
    dmax = param.mesh.zlength + hmax;           // deepest element depth below any surface
    const int ND = 65;                          // depth rows, as in the 2-D branch
    ndg = ND;
    double_vec cmi((size_t)M * M);
    double_vec T((size_t)M * M, 0.0), A((size_t)M * M, 0.0);
    heff.assign((size_t)M * M * ND, 0.0);
    // the members the lon/lat rows read, as locals (see the 2-D branch on default(none))
    const bool rows = lonlat;
    const double y0 = y0g, Lx = Lg, Ly = Lyg, r = rchunk, lat0 = latc, cl = coslatc;
    // lon/lat rows: the first inverse pass of every depth at once, UA[(l*M + m)*M + j]
    double_vec UA(rows ? (size_t)ND * M * M : 0);
    const double dm = dmax;
    #pragma omp parallel default(none) \
        shared(cmi, T, A, UA) firstprivate(M, ND, pn, rows, y0, Lx, Ly, r, lat0, cl, dm)
    {
        #pragma omp for
        for (int m = 0; m < M; ++m) {
            for (int i = 0; i < M; ++i)
                cmi[(size_t)m * M + i] = std::cos(pn * m * i);
        }
        #pragma omp for
        for (int i = 0; i < M; ++i) {
            for (int n = 0; n < M; ++n) {
                double s = 0.0;
                for (int j = 0; j < M; ++j) {
                    const double w = (j == 0 || j == M - 1) ? 0.5 : 1.0;
                    s += w * gh[(size_t)i * M + j] * cmi[(size_t)n * M + j];
                }
                T[(size_t)i * M + n] = 2.0 * s / (M - 1);
            }
        }
        #pragma omp for
        for (int m = 0; m < M; ++m) {
            for (int n = 0; n < M; ++n) {
                double s = 0.0;
                for (int i = 0; i < M; ++i) {
                    const double w = (i == 0 || i == M - 1) ? 0.5 : 1.0;
                    s += w * T[(size_t)i * M + n] * cmi[(size_t)m * M + i];
                }
                A[(size_t)m * M + n] = 2.0 * s / (M - 1);
            }
        }
        if (rows) {
            // Row j of a lon/lat chunk has east-west wave numbers km / sj, sj = cos(lat_j) / cos(latc),
            // so its first inverse pass is its own, done for every depth at once: at d_l = dmax
            // (l/(ND-1))^2, e_{l+1} = e_l q_l, q_l = q_{l-1} rr^2, q_0 = rr = e^{-k dmax/(ND-1)^2}.
            #pragma omp for
            for (int j = 0; j < M; ++j) {
                const double sj = std::cos(lat0 + (y0 + j * Ly / (M - 1)) / r) / cl;
                for (int m = 0; m < M; ++m) {
                    const double km = M_PI * m / Lx / sj;
                    const double wm = (m == 0 || m == M - 1) ? 0.5 : 1.0;
                    for (int n = 0; n < M; ++n) {
                        const double kn = M_PI * n / Ly;
                        const double wn = (n == 0 || n == M - 1) ? 0.5 : 1.0;
                        const double c = wm * wn * A[(size_t)m * M + n] * cmi[(size_t)n * M + j];
                        const double rr = std::exp(-std::sqrt(km*km + kn*kn) * dm
                                                   / ((ND - 1.0) * (ND - 1.0)));
                        double e = c, q = rr;
                        for (int l = 0; l < ND && e != 0.0; ++l) {
                            UA[((size_t)l * M + m) * M + j] += e;
                            e *= q;
                            q *= rr * rr;
                        }
                    }
                }
            }
        }
        // The depths share nothing once A is built, so each is done start to finish
        // by one thread -- hence a B/U scratch pair per thread, declared here and
        // built once on entry. dynamic: the pass over n skips modes that have already
        // decayed, so the deeper the tabulated depth the cheaper it is.
        double_vec B((size_t)M * M), U((size_t)M * M);
        #pragma omp for schedule(dynamic)
        for (int l = 0; l < ND; ++l) {
            const double u = double(l) / (ND - 1);
            const double d = dmax * u * u;
            // inverse, pass over n: U[m][j] = sum_n B[m][n] cos(pn n j)
            if (!rows) {
                for (int m = 0; m < M; ++m) {
                    for (int n = 0; n < M; ++n) {
                        const double km = M_PI * m / Lg, kn = M_PI * n / Lyg;
                        const double wm = (m == 0 || m == M - 1) ? 0.5 : 1.0;
                        const double wn = (n == 0 || n == M - 1) ? 0.5 : 1.0;
                        B[(size_t)m * M + n] = wm * wn * A[(size_t)m * M + n]
                                             * std::exp(-std::sqrt(km*km + kn*kn) * d);
                    }
                }
                for (int m = 0; m < M; ++m) {
                    for (int j = 0; j < M; ++j) {
                        double s = 0.0;
                        for (int n = 0; n < M; ++n) {
                            const double b = B[(size_t)m * M + n];
                            if (std::abs(b) < 1e-30) continue;   // mode fully decayed at this depth
                            s += b * cmi[(size_t)n * M + j];
                        }
                        U[(size_t)m * M + j] = s;
                    }
                }
            }
            else
                std::copy(UA.begin() + (size_t)l * M * M, UA.begin() + (size_t)(l + 1) * M * M,
                          U.begin());   // the rows' pass, above
            // inverse, pass over m into the table
            for (int gi = 0; gi < M; ++gi) {
                for (int gj = 0; gj < M; ++gj) {
                    double s = 0.0;
                    for (int m = 0; m < M; ++m)
                        s += U[(size_t)m * M + gj] * cmi[(size_t)m * M + gi];
                    heff[((size_t)gi * M + gj) * ND + l] = s;
                }
            }
        }
    }   // end of the single parallel region
    atten = true;
#endif
}

double SurfaceTopo::elev(const double* p) const
{
    if (!on) return 0.0;
#ifndef THREED
    return elev_at(along(p));
#else
    double u, v;
    uv(p, u, v);
    double tx = (u - x0g) / Lg * (mg - 1);
    if (tx < 0.0) tx = 0.0;
    if (tx > mg - 1) tx = mg - 1;
    int i = (int)tx;
    if (i > mg - 2) i = mg - 2;
    const double fx = tx - i;
    double ty = (v - y0g) / Lyg * (mgy - 1);
    if (ty < 0.0) ty = 0.0;
    if (ty > mgy - 1) ty = mgy - 1;
    int j = (int)ty;
    if (j > mgy - 2) j = mgy - 2;
    const double fy = ty - j;
    const double* r0 = &gh[(size_t)i * mgy + j];
    const double* r1 = r0 + mgy;
    return (1.0 - fx) * ((1.0 - fy) * r0[0] + fy * r0[1])
         + fx         * ((1.0 - fy) * r1[0] + fy * r1[1]);
#endif
}

#ifndef THREED
double SurfaceTopo::elev_at(double xq) const
{
    if (xq <= x.front()) return z.front();
    if (xq >= x.back())  return z.back();
    // Device-callable upper_bound.
    std::size_t lo = 0, hi = x.size();
    while (lo < hi) {
        const std::size_t mid = lo + (hi - lo) / 2;
        if (xq < x[mid]) hi = mid;
        else lo = mid + 1;
    }
    const std::size_t i = lo;
    const double dx = x[i] - x[i-1];
    if (dx <= 0.0) return z[i];
    return z[i-1] + (z[i] - z[i-1]) * (xq - x[i-1]) / dx;
}

double SurfaceTopo::elev_avg(double xa, double xb) const
{
    const double len = xb - xa;
    if (len <= 0.0) return elev_at(xa);
    // Trapezoid over every profile segment clipped to [xa, xb]: exact, because
    // elev_at() is linear between surface nodes and clamped constant outside them.
    double area = 0.0;
    if (xa < x.front()) area += z.front() * (std::min(xb, x.front()) - xa);
    if (xb > x.back())  area += z.back()  * (xb - std::max(xa, x.back()));
    std::size_t k = std::upper_bound(x.begin(), x.end(), xa) - x.begin();
    if (k == 0) k = 1;                        // segment (0,1) is the first one
    for (; k < x.size() && x[k-1] < xb; ++k) {
        const double xl = x[k-1], xr = x[k];
        const double dx = xr - xl;
        if (dx <= 0.0) continue;              // coincident nodes: zero-width segment
        const double a = std::max(xa, xl), b = std::min(xb, xr);
        if (b <= a) continue;
        const double slope = (z[k] - z[k-1]) / dx;
        area += 0.5 * ((z[k-1] + slope * (a - xl)) + (z[k-1] + slope * (b - xl)))
                    * (b - a);
    }
    return area / len;
}
#endif

double SurfaceTopo::heff_at(const double* p, double d) const
{
    // 2-D: bilinear on (x, depth); 3-D: trilinear on (x, y, depth). Depth is sqrt-spaced.
#ifdef THREED
    double u, v;
    uv(p, u, v);
    const int cells = mg - 1;
    double tx = (u - x0g) / Lg * (mg - 1);
#else
    const int cells = periodic ? mg : mg - 1;
    const double xfrac = (along(p) - x0g) / Lg;
    double tx = (periodic ? xfrac - std::floor(xfrac) : xfrac) * cells;
#endif
    if (tx < 0.0) tx = 0.0;
    if (tx > cells) tx = cells;
    int i = (int)tx;
    if (i > cells - 1) i = cells - 1;
    const double fx = tx - i;
    if (d < 0.0) d = 0.0;
    if (d > dmax) d = dmax;
    double tu = std::sqrt(d / dmax) * (ndg - 1);
    int l = (int)tu;
    if (l > ndg - 2) l = ndg - 2;
    const double fu = tu - l;
#ifndef THREED
    const double* r0 = &heff[(size_t)i * ndg + l];
    const double* r1 = i + 1 == mg ? &heff[l] : r0 + ndg;
    return (1.0 - fx) * ((1.0 - fu) * r0[0] + fu * r0[1])
         + fx         * ((1.0 - fu) * r1[0] + fu * r1[1]);
#else
    double ty = (v - y0g) / Lyg * (mgy - 1);
    if (ty < 0.0) ty = 0.0;
    if (ty > mgy - 1) ty = mgy - 1;
    int j = (int)ty;
    if (j > mgy - 2) j = mgy - 2;
    const double fy = ty - j;
    const double* r00 = &heff[((size_t)i * mgy + j) * ndg + l];
    const double* r01 = r00 + ndg;
    const double* r10 = r00 + (size_t)mgy * ndg;
    const double* r11 = r10 + ndg;
    const double v00 = (1.0 - fu) * r00[0] + fu * r00[1];
    const double v01 = (1.0 - fu) * r01[0] + fu * r01[1];
    const double v10 = (1.0 - fu) * r10[0] + fu * r10[1];
    const double v11 = (1.0 - fu) * r11[0] + fu * r11[1];
    return (1.0 - fx) * ((1.0 - fy) * v00 + fy * v01)
         + fx         * ((1.0 - fy) * v10 + fy * v11);
#endif
}

double SurfaceTopo::zeff(const double* p) const
{
#ifdef THREED
    const double zq = elevation(rchunk, p);
#else
    const double zq = elevation(radius, p);
#endif
    if (!on) return zq;                 // fixed-datum behavior, bit-exact
    const double h = elev(p);
    if (!atten) return zq - h;          // columnar (rigid-support end-member)
    const double d = h - zq;            // depth below the LOCAL surface
    if (d <= 0.0) return zq - h;        // at/above the surface: full load (kernel -> 1)
    return zq - heff_at(p, d);
}

// Strided array_t rows are not contiguous doubles: copy to a local coordinate first.
double SurfaceTopo::elev(ConstArrayAccessor p) const
{
    double c[NDIMS];
    for (int d = 0; d < NDIMS; ++d) c[d] = p[d];
    return elev(c);
}

double SurfaceTopo::zeff(ConstArrayAccessor p) const
{
    double c[NDIMS];
    for (int d = 0; d < NDIMS; ++d) c[d] = p[d];
    return zeff(c);
}

double SurfaceTopo::heff_at(ConstArrayAccessor p, double d) const
{
    double c[NDIMS];
    for (int dd = 0; dd < NDIMS; ++dd) c[dd] = p[dd];
    return heff_at(c, d);
}

void compute_spr_blend_weight(const Param &param, const Variables &var, RemeshScratch &rs)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Deborah-number blend weight toward the NN-remapped stress: w = 1 keeps NN
    // (high De, elastic stress memory), w = 0 takes the SPR average (low De,
    // smoothing). Evaluated on the OLD mesh, and BEFORE center_stress_to_ref:
    // visc() reads the stress trace, so centering would change its answer. The
    // weight rides through the remesh with the other element fields and is
    // consumed in spr_node_to_elem.
    {
        // De is measured against the time the stress evolved since the last remesh.
        const double dt_remesh = std::max(var.time - var.last_remesh_time, var.dt);
        const double lde0 = std::log10(param.mesh.remesh_deborah_min);
        const double lde1 = std::log10(param.mesh.remesh_deborah_max);
        double_vec *spr_blend_weight = rs.spr_blend_weight.get();
        // Host loop: visc()/shearm() read the host-side MatProps.
        #pragma acc wait
#ifndef ACC
        #pragma omp parallel for default(none) shared(param, var, spr_blend_weight) \
                firstprivate(dt_remesh, lde0, lde1)
#endif
        for (int e = 0; e < var.nelem; ++e) {
            const double t_maxwell = var.mat->visc(e) / var.mat->shearm(e);
            // t: position within [De_min, De_max], linear in log10(De) because De
            // spans decades and neither bound is a physical threshold -- only the
            // decade between them is meaningful.
            double t = (std::log10(t_maxwell / dt_remesh) - lde0) / (lde1 - lde0);
            t = std::clamp(t, 0.0, 1.0);
            // smoothstep: the cubic 3t^2 - 2t^3, i.e. the Hermite interpolant of
            // (0,0) and (1,1) with w'(0) = w'(1) = 0, so an element
            // drifting across either bound between remeshes sees the weight change
            // continuously in value AND rate. A linear ramp kinks at the bounds,
            // switching remap operator abruptly for elements sitting on one; a
            // steeper S-curve (e.g. quintic) would need a wider De window to keep
            // the same mid-range sensitivity. Monotone, and w(t=1/2) = 1/2.
            (*spr_blend_weight)[e] = t * t * (3.0 - 2.0 * t);
        }
    }
}


static const double_vec* remesh_pore_excess(const Param &param, const Variables &var)
{
    if (!param.control.has_hydraulic_diffusion) return nullptr;

    const double weight = param.mat.fluid_rho0[hydraulic_reference_material(param)] * param.control.gravity;
    const double head = param.ic.hydrostatic_head;
    // A pressure step after mechanics leaves dp = p_used - p_current.
    const bool lagged = !hydraulic_strain_form(param);
    double_vec &excess = *var.ntmp;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, excess) firstprivate(weight, head, lagged)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        const double z = (*var.coord)[n][NDIMS-1];
        excess[n] = (*var.ppressure)[n] - hydrostatic_pore_pressure(weight, z, head);
        if (lagged) excess[n] += (*var.dppressure)[n];
    }
    return &excess;
}

#pragma acc routine seq
template <bool surface_only>
static double remesh_pore_load(const Variables &var, const double_vec &excess, int e)
{
    const ConstConnAccessor conn = (*var.connectivity)[e];
    double mean = 0;
    #pragma acc loop seq
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        const int n = conn[j];
        if (surface_only && !((*var.bcflag)[n] & BOUNDZ1)) continue;
        mean += excess[n] / NODES_PER_ELEM;
    }
    return var.mat->alpha_biot(e) * mean;
}


void center_stress_to_ref(const Param &param, const Variables &var,
                          const SurfaceTopo &topo, RemeshScratch &rs)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Transfer the stress relative to the lithostat and excess pore load.
    // This removes the depth dependence for nearest-neighbor interpolation
    // and reduces extrapolation error in the SPR fit at the surface.
    const double_vec *pore_excess = remesh_pore_excess(param, var);
    double_vec *spr_p_ref_old = rs.spr_p_ref_old.get();
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, topo, spr_p_ref_old, pore_excess)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double c[NDIMS] = {0.0};
        for (int k = 0; k < NODES_PER_ELEM; ++k)
            for (int d = 0; d < NDIMS; ++d)
                c[d] += (*var.coord)[conn[k]][d];
        for (int d = 0; d < NDIMS; ++d)
            c[d] /= NODES_PER_ELEM;
        const double lithostat = ref_pressure(param, topo.zeff(c));
        double p_ref_old = lithostat;
        if (pore_excess) p_ref_old += remesh_pore_load<false>(var, *pore_excess, e);
        TensorAccessor s = (*var.stress)[e];
        // Shift diagonal components: add p_ref so stress becomes small deviatoric
        for (int d = 0; d < NDIMS; ++d) s[d] += p_ref_old;

        if (param.mat.is_plane_strain)
            (*var.stressyy)[e] += p_ref_old;

        // The new topo table can change the lithostat even at untouched elements.
        (*spr_p_ref_old)[e] = lithostat;
    }

    #pragma acc wait

}


void spr_elem_to_node(const Param &param, const Variables &var,
                      const tensor_t &stress, const double_vec *stressyy,
                      tensor_t *stress_n, double_vec *stressyy_n)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Step A: recover smooth NODAL stresses from the element-centroid stresses of
    // the OLD mesh, after center_stress_to_ref removed the reference loads.

    // dynamic registration of all fields involved in SPR
    const double* in_ptrs[MAX_SPR_FIELDS];
    int in_strides[MAX_SPR_FIELDS];
    double* out_ptrs[MAX_SPR_FIELDS];
    int out_strides[MAX_SPR_FIELDS];
    int num_fields = 0;

    auto add_field_acc = [&](tensor_t::ConstComponentAccessor in_acc, tensor_t::ComponentAccessor out_acc) {
        in_ptrs[num_fields]     = in_acc.ptr_;
        in_strides[num_fields]  = in_acc.stride_;
        out_ptrs[num_fields]    = out_acc.ptr_;
        out_strides[num_fields] = out_acc.stride_;
        num_fields++;
    };

    auto add_field_ptr = [&](const double* in_p, double* out_p) {
        in_ptrs[num_fields]     = in_p;
        in_strides[num_fields]  = 1;
        out_ptrs[num_fields]    = out_p;
        out_strides[num_fields] = 1;
        num_fields++;
    };

    for (int d = 0; d < NSTR; ++d)
        add_field_acc(stress.component_const(d), stress_n->component(d));

    if (stressyy)
        add_field_ptr(stressyy->data(), stressyy_n->data());

    // Compute SPR-recovered nodal stresses from element-centroid stresses on the old mesh.
    // Uses Zienkiewicz-Zhu superconvergent patch recovery with linear polynomial basis [1, x, y].
    // call the fused SPR kernel for all registered fields
    spr_fused_fields(var, in_ptrs, in_strides, out_ptrs, out_strides, num_fields);

    #pragma acc wait

}

#pragma acc routine seq
static void pin_surface_traction(TensorAccessor stress, const double normal[NDIMS],
                                 double normal_stress)
{
    double traction[NDIMS];
    for (int d = 0; d < NDIMS; ++d) traction[d] = stress[d] * normal[d];
    int shear = NDIMS;
    for (int i = 0; i < NDIMS; ++i) {
        for (int j = i + 1; j < NDIMS; ++j) {
            traction[i] += stress[shear] * normal[j];
            traction[j] += stress[shear] * normal[i];
            ++shear;
        }
    }

    // Keep the tangential block. With t = stress*n, subtract t*n^T and n*t^T
    // and add (n.t + normal_stress)*n*n^T to set the prescribed traction.
    double scale = normal_stress;
    for (int d = 0; d < NDIMS; ++d) scale += normal[d] * traction[d];
    shear = NDIMS;
    for (int i = 0; i < NDIMS; ++i) {
        stress[i] += normal[i] * (scale * normal[i] - 2 * traction[i]);
        for (int j = i + 1; j < NDIMS; ++j) {
            stress[shear] += (scale * normal[i] - traction[i]) * normal[j] -
                             normal[i] * traction[j];
            ++shear;
        }
    }
}

static void spr_node_to_elem(const Param &param, const Variables &var,
                             const SurfaceTopo &topo, const RemeshScratch &rs,
                             tensor_t *stress_n, const double_vec *stressyy_n,
                             const double_vec *pore_excess, tensor_t *stress, double_vec *stressyy)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Use the new-mesh surface table shared with restore_stress_from_ref().

    // Pin the top-boundary nodal stress before averaging back to elements: the SPR
    // patch fit is one-sided at surface nodes, its least reliable spot, while the
    // The pressure-centred tensor has normal stress p_ref - p_water. Add the
    // pore load below with the receiving element's Biot coefficient.
    const double sea_level = param.control.surf_base_level;
    const double rho_w_g = param.bc.has_water_loading
                         ? param.bc.sea_water_density * param.control.gravity : 0.0;
    const double_vec *spr_blend_weight = rs.spr_blend_weight.get();
    const int_vec *remesh_is_changed = rs.remesh_is_changed.get();
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, topo, stress_n) \
            firstprivate(sea_level, rho_w_g)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i = 0; i < var.surfinfo.ntop; ++i) {
        const int n = (*var.surfinfo.top_nodes)[i];
        ConstArrayAccessor x = (*var.coord)[n];
        const double z = elevation(param, x);
        const double p_water = (z < sea_level) ? rho_w_g * (sea_level - z) : 0.0;
        const double normal_stress = ref_pressure(param, topo.zeff(x)) - p_water;
        TensorAccessor stress = (*stress_n)[n];

        if (param.mesh.geometry_option == 0) {
            stress[NDIMS-1] = normal_stress;
            stress[(NDIMS-1)*2] = 0.0;
#ifdef THREED
            stress[5] = 0.0;
#endif
            continue;
        }

        // At a node use the area-weighted normal of its incident top facets.
        const Support &support = var.surfinfo.support_surf;
        const int *patch = support.patch(i);
        double normal[NDIMS] = {};
        for (int k = 0; k < support.size(i); ++k) {
            double face_normal[NDIMS];
            facet_area_normal(var.coord->view_const((*var.connectivity_surface)[patch[k]]),
                              face_normal);
            for (int d = 0; d < NDIMS; ++d) normal[d] += face_normal[d];
        }
        double norm2 = 0.0;
        for (int d = 0; d < NDIMS; ++d) norm2 += normal[d] * normal[d];
        if (norm2 > 0.0) {
            const double inv_norm = 1.0 / std::sqrt(norm2);
            for (int d = 0; d < NDIMS; ++d) normal[d] *= inv_norm;
        } else {
            double point[NDIMS];
            for (int d = 0; d < NDIMS; ++d) point[d] = x[d];
            up_direction(param, point, normal);
        }
        pin_surface_traction(stress, normal, normal_stress);
    }

    // Snapshot the NN-remapped stress before the SPR average overwrites it. On
    // entry *stress holds the NN-remapped copy (nn_interpolate_elem_fields),
    // already pressure-centered on the old mesh, so the snapshot, the SPR average
    // and the p_ref restore (Step C') all live in the same centered variable.
    // Consumers: the surface fallback, the Deborah blend and the untouched-element
    // carry-through below.
    tensor_t stress_nn(var.nelem);
    double_vec stressyy_nn(stressyy ? var.nelem : 0);
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, stress, stressyy, stress_nn, stressyy_nn)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        ConstTensorAccessor s = (*stress)[e];
        TensorAccessor s_nn = stress_nn[e];
        for (int d = 0; d < NSTR; ++d)
            s_nn[d] = s[d];
        if (stressyy)
            stressyy_nn[e] = (*stressyy)[e];
    }

    // ----------------------------------------------------------------
    // Step C: Average SPR nodal stresses -> new element stresses.
    // In plane strain the out-of-plane sigma_yy is part of the mean stress and
    // enters the compressiveness test below, so it is averaged here too.
    // ----------------------------------------------------------------
    for (int d = 0; d < NSTR; ++d)
        average_nodal_to_elem(stress_n->component_const(d), *var.connectivity,
                              var.nelem, stress->component(d));

    if (stressyy)
        average_nodal_to_elem(static_cast<const double*>(stressyy_n->data()), *var.connectivity,
                              var.nelem, stressyy->data());

    // Fallback: where the SPR average left a surface element LESS compressive
    // (spurious tension) than before the remesh, restore the pre-remesh stress.
    // The measure is the mean stress (trace); sigma_yy is reverted atomically
    // with the in-plane tensor so the element is never left in a mixed state.
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, stress, stressyy, stress_nn, stressyy_nn, pore_excess)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i = 0; i < var.ntop_elems; ++i) {
        int e = (*var.top_elems)[i];
        TensorAccessor s = (*stress)[e];
        if (pore_excess) s[NDIMS-1] += remesh_pore_load<true>(var, *pore_excess, e);
        ConstTensorAccessor s_nn = stress_nn[e];
        double p = 0.0, p_spr = 0.0;
        for (int d = 0; d < NDIMS; ++d) {
            p_spr += s[d];
            p += s_nn[d];
        }
        if (stressyy) {
            p_spr += (*stressyy)[e];
            p += stressyy_nn[e];
        }
        if (p < p_spr) {
            for (int d = 0; d < NSTR; ++d) s[d] = s_nn[d];
            if (stressyy) (*stressyy)[e] = stressyy_nn[e];
        }
    }

    // Untouched elements (STRICTLY is_changed == 0: -1 = ACM-failed nearest-copy
    // is NOT an identity map) keep the pre-remesh stress verbatim (bit-exact), the
    // same treatment every other element field gets from inject_field; the remaining
    // elements take the Deborah blend of NN (w: elastic stress memory) vs the SPR
    // average (1 - w: smooths element-scale noise in low-viscosity regions).
    // Runs after the surface fallback: where the fallback restored the NN stress
    // the blend is a no-op, never making a surface element less compressive again.
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, stress, stressyy, stress_nn, stressyy_nn, \
            remesh_is_changed, spr_blend_weight)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        TensorAccessor s = (*stress)[e];
        ConstTensorAccessor s_nn = stress_nn[e];
        if ((*remesh_is_changed)[e] == 0) {
            for (int d = 0; d < NSTR; ++d)
                s[d] = s_nn[d];
            if (stressyy)
                (*stressyy)[e] = stressyy_nn[e];
        }
        else {
            const double w = (*spr_blend_weight)[e];
            for (int d = 0; d < NSTR; ++d)
                s[d] = w * s_nn[d] + (1.0 - w) * s[d];
            if (stressyy)
                (*stressyy)[e] = w * stressyy_nn[e] + (1.0 - w) * (*stressyy)[e];
        }
    }
    // Drain the async loop above: it reads stress_nn and stressyy_nn, which return frees.
    #pragma acc wait

}


void restore_stress_from_ref(const Param &param, const Variables &var,
                             const SurfaceTopo &topo, const RemeshScratch &rs,
                             tensor_t *stress, double_vec *stressyy, bool averaged)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Restore total stress using the reference loads of the receiving elements.
    // The window average already contains the pore load of each sample in time.
    const double_vec *pore_excess = averaged ? nullptr : remesh_pore_excess(param, var);
    tensor_t *stress_n = averaged ? rs.avg_stress_n.get() : rs.stress_n.get();
    if (stress_n)
        spr_node_to_elem(param, var, topo, rs, stress_n, rs.stressyy_n.get(),
                         pore_excess, stress, stressyy);

    const int_vec *remesh_is_changed = rs.remesh_is_changed.get();
    const double_vec *spr_p_ref_old = rs.spr_p_ref_old.get();
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, stress, stressyy, topo, \
            remesh_is_changed, spr_p_ref_old, pore_excess)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        double p_ref;
        if ((*remesh_is_changed)[e] == 0) {
            // Keep the old lithostat for untouched elements.
            p_ref = (*spr_p_ref_old)[e];
        } else {
            ConstConnAccessor conn = (*var.connectivity)[e];
            double c[NDIMS] = {0.0};
            for (int k = 0; k < NODES_PER_ELEM; ++k)
                for (int d = 0; d < NDIMS; ++d)
                    c[d] += (*var.coord)[conn[k]][d];
            for (int d = 0; d < NDIMS; ++d)
                c[d] /= NODES_PER_ELEM;
            p_ref = ref_pressure(param, topo.zeff(c));
        }
        if (pore_excess) p_ref += remesh_pore_load<false>(var, *pore_excess, e);
        TensorAccessor s = (*stress)[e];
        for (int d = 0; d < NDIMS; ++d) s[d] -= p_ref;

        if (stressyy)
            (*stressyy)[e] -= p_ref;
    }

    #pragma acc wait

}

void clear_unused_surface_dt_controls(double_vec& controls)
{
    const double option = controls[DT_CONTROLS_V1];
    const bool diffuses = option == 1 || option == 102;
    const int used = diffuses ? (NDIMS == 2 ? 3 : 1) : 0;
    std::fill_n(controls.begin() + DT_CONTROLS_V1 + 1 + used, 3 - used, 0.0);
}

double_vec dt_controls(const Param& param)
{
    // Checkpoint order; changing it requires a new dt-controls version. Version 2 appends the
    // surface diffusion controls to version 1's DT_CONTROLS_V1 entries.
    const Control& c = param.control;
    double_vec controls{static_cast<double>(c.has_PT), c.fixed_dt, c.dt_fraction,
                        static_cast<double>(c.is_quasi_static), c.inertial_scaling,
                        c.characteristic_speed, static_cast<double>(c.use_global_velocity_scaling),
                        static_cast<double>(c.mass_scaling_reference_speed), c.rsf_dtheta_max,
                        static_cast<double>(c.has_thermal_diffusion),
                        static_cast<double>(c.has_hydraulic_diffusion),
                        static_cast<double>(c.surface_process_option), c.surface_diffusivity,
                        c.surf_diff_ratio_terrig, c.surf_diff_ratio_marine};
    clear_unused_surface_dt_controls(controls);
    return controls;
}

// The largest diffusivity surface_process_option 1 and 102 apply to the top, whose explicit
// update compute_dt bounds; 0 without them. In 2D the terrigenous and marine ratios scale it.
double surface_diffusivity_max(const Param& param)
{
    const Control& c = param.control;
    if (c.surface_process_option != 1 && c.surface_process_option != 102) return 0;
#ifdef THREED
    return c.surface_diffusivity;
#else
    return c.surface_diffusivity * std::max({1.0, c.surf_diff_ratio_terrig, c.surf_diff_ratio_marine});
#endif
}

double compute_dt(const Param& param, Variables& var)
{
    const bool fixed_step = param.control.fixed_dt != 0;
    if (fixed_step && !param.control.use_global_velocity_scaling) return param.control.fixed_dt;

#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::TimeStep, var, 0.0)) {
        const double dt = var.mpi->result();
        // The op reports a NaN velocity or dt <= 0 below and returns a non-positive
        // dt. The error frame gathers every field to rank zero, and die() stops the workers.
        if (dt <= 0) {
            var.output->write_exact_error(var);
            die(EXIT_RUNTIME_NAN);
        }
        return dt;
    }
    // Inside the op every rank sees the same reduced counts and limits, so all
    // ranks fail together; the op returns the failure to rank zero (above).
    const bool in_op = var.mpi && var.mpi->in_kernel();
#else
    const bool in_op = false;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);

    // dynamic dt
    double dt_maxwell = std::numeric_limits<double>::max();
    double dt_rsf = std::numeric_limits<double>::max();
    double dt_diffusion = std::numeric_limits<double>::max();
    double hydro_diffusivity = 0;
    double dt_hydro_wave = std::numeric_limits<double>::max();
    double hydro_wave_length = std::numeric_limits<double>::max();
    double hydro_wave_floor = std::numeric_limits<double>::max();
    const bool drained_wave_limit = hydraulic_uses_drained_wave_limit(param);
    double minl = std::numeric_limits<double>::max();
    const bool uses_rsf_state_step_limit =
        (param.mat.rheol_type & MatProps::rh_rsf) &&
        param.mat.state_var_model == 1 &&
        param.control.rsf_slip_rate_projection_option ==
            rsf_slip_rate_projection_total_strain_rate;
    const double rsf_dtheta_max = uses_rsf_state_step_limit ?
        param.control.rsf_dtheta_max : 0.0;

    // double_vec velocity_x_element(var.nelem, 0.0);
    // double_vec velocity_y_element(var.nelem, 0.0);
    // double_vec velocity_z_element(var.nelem, 0.0); // Used only for 3D
    // double vx_element = 0.0, vy_element = 0.0, vz_element = 0.0;
    // Global max velocity for elements
    double global_max_vem = 0.0;
    double global_dt_min = std::numeric_limits<double>::max(); // based on length and S wave velocity
    int nan_elem_count = 0;

#ifndef ACC
    #pragma omp parallel for reduction(min:minl, dt_maxwell, dt_rsf, dt_diffusion, dt_hydro_wave, hydro_wave_length, hydro_wave_floor, global_dt_min) \
        reduction(max: global_max_vem, hydro_diffusivity) reduction(+: nan_elem_count) \
        default(none) shared(param, var) firstprivate(rsf_dtheta_max,drained_wave_limit,fixed_step,mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    // No private() clause needed: vx/vy/vz_element are declared inside the loop.
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:minl, dt_maxwell, dt_rsf, dt_diffusion, dt_hydro_wave, hydro_wave_length, hydro_wave_floor, global_dt_min) \
        reduction(max: global_max_vem, hydro_diffusivity) reduction(+: nan_elem_count) async firstprivate(drained_wave_limit,fixed_step,mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee; ++e) {

        double vx_element = 0.0, vy_element = 0.0, vz_element = 0.0;
        int n0 = (*var.connectivity)[e][0];
        int n1 = (*var.connectivity)[e][1];
        int n2 = (*var.connectivity)[e][2];

        // Mean of the element's nodal velocities
        ConstArrayIndirectAccessor v = var.vel->view_const((*var.connectivity)[e]);
        double weight = 1.0 / NODES_PER_ELEM; 

        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            vx_element += v[j][0] * weight;
            vy_element += v[j][1] * weight;
#ifdef THREED
            vz_element += v[j][2] * weight;
#endif
        }

//         velocity_x_element[e] = vx_element;
//         velocity_y_element[e] = vy_element;
// #ifdef THREED
//         velocity_z_element[e] = vz_element;
// #endif

        // Magnitude of the element-mean velocity
#ifdef THREED
        double max_vem = std::sqrt(vx_element*vx_element + vy_element*vy_element + vz_element*vz_element);
#else
        double max_vem = std::sqrt(vx_element*vx_element + vy_element*vy_element);
#endif

        global_max_vem = std::max(global_max_vem, max_vem);
        // max() silently drops NaN, deflating vmax and inflating the velocity-based dt
        // limits -- count NaN here so a blow-up fails fast instead of spewing frames.
        nan_elem_count += (max_vem != max_vem);

        // Fixed-time GVS still builds its mass from the accepted velocity scale.
        if (fixed_step) continue;

        ConstArrayAccessor a = (*var.coord)[n0];
        ConstArrayAccessor b = (*var.coord)[n1];
        ConstArrayAccessor c = (*var.coord)[n2];

        // min height of this element
        double minh;
#ifdef THREED
        {
            int n3 = (*var.connectivity)[e][3];
            ConstArrayAccessor d = (*var.coord)[n3];

            // max facet area of this tet
            double maxa = std::max(std::max(triangle_area(a, b, c),
                                            triangle_area(a, b, d)),
                                   std::max(triangle_area(c, d, a),
                                            triangle_area(c, d, b)));
            minh = 3 * (*var.volume)[e] / maxa;
        }
#else
        {
            // max edge length of this triangle
            double maxl = std::sqrt(std::max(std::max(dist2(a, b),
                                                      dist2(b, c)),
                                             dist2(a, c)));
            minh = 2 * (*var.volume)[e] / maxl;
        }
#endif
        dt_maxwell = std::min(dt_maxwell,
                              0.5 * var.mat->visc_min / (1e-40 + var.mat->shearm(e)));
        if (rsf_dtheta_max > 0) {
            const double rate =
                2.0 * minh * current_strain_rate_invariant(var, e);
            const double dc = var.mat->d_c(e);
            if (rate > 0 && dc > 0)
                dt_rsf = std::min(
                    dt_rsf, rsf_dtheta_max * dc / rate);
            const double theta = (*var.state_variable)[e];
            if (theta > 0)
                dt_rsf = std::min(
                    dt_rsf, rsf_dtheta_max * theta);
        }
        if (param.control.has_thermal_diffusion)
            dt_diffusion = std::min(dt_diffusion,
                                    0.5 * minh * minh / var.mat->therm_diff_max);
        
        const bool hydraulic = param.control.has_hydraulic_diffusion && hydraulic_element(*var.mat, e);
        const double inverse_biot = hydraulic ? hydraulic_inverse_biot_modulus(*var.mat, e) : 0;
        const double diffusivity = hydraulic
            ? hydraulic_mobility(*var.mat, e) / hydraulic_storage(param, *var.mat, e, inverse_biot) : 0;
        hydro_diffusivity = std::max(hydro_diffusivity, diffusivity);
        minl = std::min(minl, minh);
        const double dry_density = var.mat->rho(e);
        const double inertial_modulus = mass_scaling_modulus(param, *var.mat, e);

        if (hydraulic && hydraulic_strain_form(param)) {
            double modulus = var.mat->bulkm(e) + 4.0/3.0*var.mat->shearm(e);
            if (!drained_wave_limit) {
                const double alpha = var.mat->alpha_biot(e);
                modulus += alpha*alpha / inverse_biot;
            }
            // Use the same CFL safety factor (1/5) as global_dt_min below.
            if (!param.control.is_quasi_static) {
                const double speed = std::sqrt(modulus / hydraulic_bulk_density(*var.mat, e));
                dt_hydro_wave = std::min(dt_hydro_wave, minh / (5*speed));
            } else {
                // rho_fict = K/(S*v)^2. Divide this length by S*v after
                // reducing the global velocity, using the same GVS mass floor.
                hydro_wave_length = std::min(hydro_wave_length,
                    minh*std::sqrt(var.mat->bulkm(e)/modulus)/5);
                if (param.control.use_global_velocity_scaling) {
                    const double density_floor = dry_density*var.mat->bulkm(e) / inertial_modulus;
                    hydro_wave_floor = std::min(hydro_wave_floor,
                        minh*std::sqrt(density_floor/modulus)/5);
                }
            }
        }

        // Find global min delta t to meet CFL condition
        global_dt_min = std::min(
            global_dt_min,
            minh / std::sqrt(inertial_modulus / dry_density) / 5.0);
    }

    #pragma acc wait

#ifndef THREED
    double radial_dt = fixed_step ? std::numeric_limits<double>::max() : radial_surface_dt_limit(param, var);
#endif
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        if (!fixed_step) {
            double limits[] = {minl, dt_maxwell, dt_rsf, dt_diffusion, global_dt_min,
                               dt_hydro_wave, hydro_wave_length, hydro_wave_floor
#ifndef THREED
                               , radial_dt
#endif
            };
            var.mpi->minimum(limits, std::size(limits));
            minl=limits[0]; dt_maxwell=limits[1]; dt_rsf=limits[2]; dt_diffusion=limits[3];
            global_dt_min=limits[4]; dt_hydro_wave=limits[5];
            hydro_wave_length=limits[6]; hydro_wave_floor=limits[7];
#ifndef THREED
            radial_dt=limits[8];
#endif
        }
        double maxima[] = {global_max_vem, hydro_diffusivity};
        var.mpi->maximum(maxima, fixed_step ? 1 : 2);
        global_max_vem=maxima[0]; hydro_diffusivity=maxima[1];
        nan_elem_count=var.mpi->sum(nan_elem_count);
    }
#endif

    // check_nan() is the broad detector, but the regular frame path Output::write() never
    // calls it (only write_exact() does), so this narrow check closes that gap. Not a
    // universal net: compute_dt runs every slow_updates_interval steps, so a NaN that
    // reaches the markers first exits EXIT_RUNTIME_LOOKUP instead.
    if (nan_elem_count > 0) {
        if (mpi_reports(var))
            std::cerr << "Error: NaN velocity in " << nan_elem_count
                      << " elements at step " << var.steps
                      << " -- stopping before writing further frames.\n";
        if (in_op) return 0;
        // write_exact_error() runs check_nan(), which dies on any NaN it finds in vel;
        // the die() below still covers an element mean gone NaN from Inf - Inf.
        if (var.output) var.output->write_exact_error(var);
        die(EXIT_RUNTIME_NAN);
    }

    global_max_vem = std::max(global_max_vem, var.max_vbc_val);
    var.max_global_vel_mag = global_max_vem;
    if (fixed_step) return param.control.fixed_dt;
    var.global_dt_min = global_dt_min;

    double max_vbc_val;
    if (param.control.characteristic_speed == 0) {
        max_vbc_val = var.max_vbc_val;
        if (param.control.surface_process_option > 0)
            max_vbc_val = std::max(max_vbc_val, var.surfinfo.max_surf_vel*5e-1);
    }
    else
        max_vbc_val = param.control.characteristic_speed;

    // surface_process_option 1 and 102 diffuse the top explicitly, as temperature is above
    double dt_surface = std::numeric_limits<double>::max();
    const double surface_diffusivity = surface_diffusivity_max(param);
    if (surface_diffusivity > 0)
        dt_surface = 0.5 * minl * minl / surface_diffusivity;
#ifndef THREED
    dt_surface = std::min(dt_surface, radial_dt);
#endif

    double dt_advection = 0;
    double dt_elastic = 0;

    if (hydraulic_strain_form(param) && param.control.is_quasi_static) {
        const double scale = param.control.inertial_scaling *
            (param.control.use_global_velocity_scaling ? global_max_vem : max_vbc_val);
        dt_hydro_wave = hydro_wave_length/scale;
        // max(min(a),min(b)) <= min(max(a,b)): conservative also for mixed
        // materials whose velocity ceiling is reached in different elements.
        if (param.control.use_global_velocity_scaling)
            dt_hydro_wave = std::max(dt_hydro_wave, hydro_wave_floor);
    }

    if(param.control.use_global_velocity_scaling)
    {
        dt_advection = 0.5 * minl / global_max_vem;
        dt_elastic = (param.control.is_quasi_static) ?
        0.5 * minl / (global_max_vem * param.control.inertial_scaling) :
        0.5 * minl / std::sqrt(param.mat.bulk_modulus[0] / param.mat.rho0[0]);
        dt_elastic = std::max(dt_elastic, global_dt_min);
    }
    else
    {
        dt_advection = 0.5 * minl / max_vbc_val;
        dt_elastic = (param.control.is_quasi_static) ?
        0.5 * minl / (max_vbc_val * param.control.inertial_scaling) :
        0.5 * minl / std::sqrt(param.mat.bulk_modulus[param.mat.mattype_ref] / param.mat.rho0[param.mat.mattype_ref]);
    }

    // The step is the smallest of the limits, times dt_fraction.
    const double dt_hydro_diffusion = hydro_diffusivity > 0
        ? 0.5 * minl * minl / hydro_diffusivity : std::numeric_limits<double>::max();
    double dt = std::min({dt_elastic, dt_maxwell, dt_rsf, dt_advection,
                          dt_diffusion, dt_hydro_diffusion, dt_hydro_wave, dt_surface}) *
                param.control.dt_fraction;
    if (param.debug.dt && mpi_reports(var)) {
        std::cout << "step #" << var.steps << "  dt: " << dt_maxwell << " "
                  << dt_rsf << " " << dt_diffusion << " "
                  << dt_hydro_diffusion << " " << dt_advection << " " << dt_elastic
                  << " " << dt_surface << " sec, hydraulic wave limit = " << dt_hydro_wave << " sec\n";
    }
    if (dt <= 0) {
        if (mpi_reports(var))
            std::cerr << "Error: dt <= 0!  " << dt_maxwell << " " << dt_rsf
                      << " " << dt_diffusion
                      << " " << dt_hydro_diffusion << " " << dt_advection << " " << dt_elastic
                      << " " << dt_surface << " sec, hydraulic wave limit = " << dt_hydro_wave << " sec\n";
        if (in_op) return dt;
        if (var.output) var.output->write_exact_error(var);
        die(EXIT_RUNTIME_NAN);
    }
    
    return dt;
}

void compute_mass(const Param &param, const Variables &var,
                  double max_vbc_val, double_vec &volume_n,
                  double_vec &mass, double_vec &tmass, double_vec &hmass, double_vec &ymass,
                  elem_cache &tmp_result, bool rebuild_hydraulics)

{
#ifdef USEMPI
    const MpiOp op = rebuild_hydraulics ? MpiOp::Mass : MpiOp::MassFixedHydraulics;
    if (var.mpi && var.mpi->dispatch(op, var, max_vbc_val)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE_DETAIL(__FUNCTION__);
    const double pseudo_speed = max_vbc_val * param.control.inertial_scaling; // for non-ATP using max velocity on boundary
    const double pseudo_speed_ATP = var.max_global_vel_mag * param.control.inertial_scaling; // for ATP using global max velocity

    const bool hydraulic = rebuild_hydraulics && param.control.has_hydraulic_diffusion;
    if (hydraulic) var.mat->hydro_step_limit = 0;
    constexpr int hydraulic_mass_slot = 4, hydraulic_check_slot = 5;

#ifndef ACC
#ifdef GPP1X
    #pragma omp parallel default(none) shared(var, param, volume_n, mass, tmass, hmass, ymass, pseudo_speed, pseudo_speed_ATP, tmp_result) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,hydraulic)
#else
    #pragma omp parallel default(none) shared(var, param, volume_n, mass, tmass, hmass, ymass, tmp_result) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,hydraulic)
#endif
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,hydraulic)
        for (int e=mpi_eb; e<mpi_ee;e++) {
            ElemCacheAccessor tr = tmp_result[e];
            double rho;

            if (param.control.is_quasi_static) {
                const double speed = param.control.use_global_velocity_scaling
                    ? std::min(pseudo_speed_ATP,
                               std::sqrt(mass_scaling_modulus(param, *var.mat, e) / var.mat->rho(e)))
                    : pseudo_speed;
                rho = var.mat->bulkm(e) / (speed * speed);
            } else {
                rho = param.control.has_hydraulic_diffusion
                    ? hydraulic_bulk_density(*var.mat, e) : var.mat->rho(e);
            }

            double m = rho * (*var.volume)[e] / NODES_PER_ELEM;
            const double tm = param.control.has_thermal_diffusion
                ? var.mat->rho(e) * var.mat->cp(e) * (*var.volume)[e] / NODES_PER_ELEM : 0.0;
            if (hydraulic) {
                if (hydraulic_element(*var.mat, e)) {
                    const double storage = hydraulic_storage(param, *var.mat, e);
                    const double diffusivity = hydraulic_mobility(*var.mat, e) / storage;
                    tr[hydraulic_mass_slot] = storage * (*var.volume)[e] / NODES_PER_ELEM;
                    tr[hydraulic_check_slot] = !(storage > 0 && std::isfinite(storage)) ||
                                              !std::isfinite(diffusivity) || diffusivity < 0;
                } else {
                    tr[hydraulic_mass_slot] = 0;
                    tr[hydraulic_check_slot] = 0;
                }
            }
            double ym = 9 * (*var.mat).bulkm(e) * (*var.mat).shearm(e) / (3 * (*var.mat).bulkm(e) + (*var.mat).shearm(e)) / NODES_PER_ELEM; // Young's modulus

            tr[0] = (*var.volume)[e];
            tr[1] = m;
            tr[2] = tm;
            tr[3] = ym;
        }

#if !defined(ACC) && defined(USEMPI)
        #pragma omp master
#endif
        {
            mpi_begin_gather(var,tmp_result,hydraulic ? hydraulic_check_slot : hydraulic_mass_slot);
        }
#if !defined(ACC) && defined(USEMPI)
        #pragma omp barrier
#endif
        const int passes=mpi_gather_passes(var);
        for(int pass=0;pass<passes;++pass) {
            if(pass==1) {
#if !defined(ACC) && defined(USEMPI)
                #pragma omp master
#endif
                mpi_finish_gather(var);
#if !defined(ACC) && defined(USEMPI)
                #pragma omp barrier
#endif
            }
            const MpiNodeRows rows=mpi_gather_nodes(var,pass);
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(rows,hydraulic)
            for(int row=0;row<rows.count;++row) {
                const int n=rows.ids?rows.ids[row]:row;
                volume_n[n]=0;
                mass[n]=0;
                tmass[n]=0;
                if (hydraulic) hmass[n]=0;
                ymass[n]=0;
        
                const int npatch = var.support.size(n);
                const int* patch = var.support.patch(n);
                for (int i=0; i<npatch; ++i) {
                    ConstElemCacheAccessor tr = tmp_result[patch[i]];
                    volume_n[n] += tr[0];
                    mass[n] += tr[1];
                    if (param.control.has_thermal_diffusion)
                        tmass[n] += tr[2];
                    if (hydraulic) hmass[n] += tr[hydraulic_mass_slot];
                    ymass[n] += tr[3];
                }
            }
        }
    }

    if (hydraulic) {
        int invalid_hydraulics = 0;
#ifndef ACC
        #pragma omp parallel for default(none) shared(tmp_result) firstprivate(mpi_eb,mpi_ee) reduction(|:invalid_hydraulics)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee) reduction(|:invalid_hydraulics)
        for (int e = mpi_eb; e < mpi_ee; ++e)
            invalid_hydraulics |= tmp_result[e][hydraulic_check_slot] != 0;
        #pragma acc wait
        if (mpi_any(var, invalid_hydraulics))
            die_together(EXIT_RUNTIME_NAN, "Invalid current hydraulic properties.");
    }
}


double elem_quality(const array_t &coord, const conn_t &connectivity,
                    const double_vec &volume, int e)
{
    /* This function returns the quality (0~1) of the element.
     * The quality of an equidistant (i.e. best quality) tetrahedron/triangle is 1.
     */
    double quality;
    double vol = volume[e];
    int n0 = connectivity[e][0];
    int n1 = connectivity[e][1];
    int n2 = connectivity[e][2];

    ConstArrayAccessor a = coord[n0];
    ConstArrayAccessor b = coord[n1];
    ConstArrayAccessor c = coord[n2];

#ifdef THREED
    {
        int n3 = connectivity[e][3];
        ConstArrayAccessor d = coord[n3];
        double normalization_factor = 216 * std::sqrt(3);

        double area_sum = (triangle_area(a, b, c) +
                           triangle_area(a, b, d) +
                           triangle_area(c, d, a) +
                           triangle_area(c, d, b));
        quality = normalization_factor * vol * vol / (area_sum * area_sum * area_sum);
    }
#else
    {
        double normalization_factor = 4 * std::sqrt(3);

        double dist2_sum = dist2(a, b) + dist2(b, c) + dist2(a, c);
        quality = normalization_factor * vol / dist2_sum;
    }
#endif

    return quality;
}


double worst_elem_quality(const array_t &coord, const conn_t &connectivity,
                          const double_vec &volume, int &worst_elem)
{
    // Two device passes (min, then first element attaining it) reproduce the serial scan's
    // "first strict minimum" exactly; min is order-independent. A host loop would migrate
    // coord/connectivity/volume off the device on every quality check.
    int n = (int)volume.size();
    double q = 1;
#ifndef ACC
    #pragma omp parallel for default(none) shared(coord, connectivity, volume, n) reduction(min:q)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:q) async
    for (int e=0; e<n; e++) {
        double quality = elem_quality(coord, connectivity, volume, e);
        if (quality < q) q = quality;
    }
    #pragma acc wait
    int w = INT_MAX;
    if (q < 1) {
#ifndef ACC
        #pragma omp parallel for default(none) shared(coord, connectivity, volume, n, q) reduction(min:w)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:w) async
        for (int e=0; e<n; e++) {
            if (e < w && elem_quality(coord, connectivity, volume, e) == q) w = e;
        }
        #pragma acc wait
        if (w == INT_MAX)   // the two passes must evaluate elem_quality identically
            die(EXIT_INTERNAL_ASSERT, "worst_elem_quality: no element attains the minimum quality");
    }
    worst_elem = (w < INT_MAX) ? w : 0;   // 0 when no element is below 1
    return q;
}

// PT's damping length: a box's longest side; with geometry_option 1 the larger of the thickness
// and the longest arc of the top (at most half a great circle), capped at three times the
// thickness (a heuristic).
static double domain_length(const Param &param)
{
    const Mesh &m = param.mesh;
    if (m.geometry_option == 0) {
        double length = std::max(m.xlength, m.zlength);
#ifdef THREED
        length = std::max(length, m.ylength);
#endif
        return length;
    }
#ifdef THREED
    const double arc = m.chunk_option == 1 ? std::max(m.xlength, m.ylength)
        : m.chunk_option == 2 ? M_PI * m.outer_radius
        : m.outer_radius * std::max(m.lon_max - m.lon_min, m.lat_max - m.lat_min) * DEG2RAD;
#else
    const double arc = m.outer_radius * sector_span(m) * DEG2RAD;
#endif
    return std::min(std::max(std::min(arc, M_PI * m.outer_radius), m.zlength), 3 * m.zlength);
}

void compute_pt_factors(const Param& param, const Variables& var,
                        double_vec& stress_fraction, double_vec& mobility,
                        double_vec& height, double_vec& effective_viscosity)
{
    // Localized Räss et al. (2022), effective viscosity and dual-time factors.
    // The physical constitutive target is evaluated elsewhere; these factors
    // affect the route to equilibrium, never the stored physical history.
    #pragma acc wait
    const int ee = mpi_element_end(var), nn = mpi_node_end(var);
    const bool adaptive = param.control.PT_option == 1;
    double length = domain_length(param);
    if (!(length > 0 && var.dt > 0 && std::isfinite(var.dt)))
        die_together(EXIT_CONFIG_VALUE, "PT requires positive domain length and physical dt.");
    int bad = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, height, effective_viscosity, stress_fraction) firstprivate(length, adaptive, ee, nn) reduction(|:bad)
#endif
    #pragma acc parallel loop gang vector firstprivate(adaptive, ee, nn) reduction(|:bad)
    for (int e=0; e<ee; ++e) {
        double dx[NODES_PER_ELEM], dz[NODES_PER_ELEM];
#ifdef THREED
        double dy[NODES_PER_ELEM];
        get_local_shape_fn(var, e, dx, dy, dz);
#else
        get_local_shape_fn(var, e, dx, dz);
#endif
        double maxgrad2 = 0;
        for (int k=0; k<NODES_PER_ELEM; ++k) {
            double g2 = dx[k]*dx[k] + dz[k]*dz[k];
#ifdef THREED
            g2 += dy[k]*dy[k];
#endif
            maxgrad2 = std::max(maxgrad2, g2);
        }
        const double h = 1/std::sqrt(maxgrad2);
        const double shear = var.mat->shearm(e);
        const double bulk = var.mat->bulkm(e);
        double effective = shear*var.dt;
        if (param.mat.rheol_type & MatProps::rh_viscous) {
            const double visc = (*var.viscosity)[e];
            effective = (param.mat.rheol_type & MatProps::rh_elastic)
                ? 1/(1/effective + 1/visc) : visc;
        }
        // Include compressional stiffness in the pseudo-wave bound, including
        // the elastic volumetric response of the pure viscous branch.
        const double ratio = std::max(1.0, bulk*var.dt/effective);
        const double theta = param.control.PT_Re*param.control.PT_CFL*h/((ratio+2)*length);
        bad |= !(effective > 0 && std::isfinite(effective) && theta > 0 && std::isfinite(theta));
        effective_viscosity[e] = effective;
        // Both options run the checks above; ADR uses only the effective
        // viscosity, so height and stress_fraction serve the other option.
        if (!adaptive) {
            height[e] = h;
            stress_fraction[e] = theta/(1+theta);
        }
    }
    mpi_sync(var, effective_viscosity, MpiEntity::Element);
    if (!adaptive) mpi_sync(var, height, MpiEntity::Element);
    if (mpi_any(var, bad))
        die_together(EXIT_CONFIG_VALUE, "PT requires finite positive material stiffness, viscosity and element height.");
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, height, effective_viscosity, mobility) firstprivate(length, adaptive, ee, nn) reduction(|:bad)
#endif
    #pragma acc parallel loop gang vector firstprivate(adaptive, ee, nn) reduction(|:bad)
    for (int n=0; n<nn; ++n) {
        double h = std::numeric_limits<double>::max(), visc = 0, volume = 0;
        const int* patch = var.support.patch(n);
        for (int k=0; k<var.support.size(n); ++k) {
            const int e = patch[k];
            if (!adaptive) h = std::min(h, height[e]);
            visc = std::max(visc, effective_viscosity[e]);
            volume += (*var.volume)[e]/NODES_PER_ELEM;
        }
        bad |= !(visc > 0 && volume > 0);
        if (!adaptive)
            mobility[n] = param.control.PT_CFL*h*length/(param.control.PT_Re*visc*volume);
    }
    if (mpi_any(var, bad))
        die_together(EXIT_MESH_QUALITY, "PT node has no positive-volume material support.");
}

void compute_pt_mass(const Variables& var, const double_vec& effective_viscosity,
                     double_vec& elem_rows, array_t& mass)
{
    // Fictitious mass for adaptive dynamic relaxation (Underwood 1983): the
    // Gershgorin row sum of the elastic/viscous velocity stiffness, so every
    // eigenvalue of that mass-scaled reference has magnitude at most 1.
    // This does not bound the full nonlinear constrained operator. The bulk part
    // uses the elastic volumetric response, as in compute_pt_factors.
    #pragma acc wait
    const int nn = mpi_node_end(var);
    const int nrow = NODES_PER_ELEM*NDIMS;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, effective_viscosity, elem_rows) firstprivate(nrow)
#endif
    #pragma acc parallel loop gang vector
    for (int e=0; e<var.nelem; ++e) {
        double grad[NDIMS][NODES_PER_ELEM];
#ifdef THREED
        get_local_shape_fn(var, e, grad[0], grad[1], grad[2]);
#else
        get_local_shape_fn(var, e, grad[0], grad[1]);
#endif
        const double eta = effective_viscosity[e];
        const double lambda = var.mat->bulkm(e)*var.dt - 2*eta/3;
        const double volume = (*var.volume)[e];
        for (int a=0; a<NODES_PER_ELEM; ++a)
            for (int i=0; i<NDIMS; ++i) {
                double sum = 0;
                for (int b=0; b<NODES_PER_ELEM; ++b) {
                    double dot = 0;
                    for (int k=0; k<NDIMS; ++k) dot += grad[k][a]*grad[k][b];
                    for (int j=0; j<NDIMS; ++j)
                        sum += std::fabs(lambda*grad[i][a]*grad[j][b] +
                                         eta*((i == j ? dot : 0) + grad[j][a]*grad[i][b]));
                }
                elem_rows[e*nrow + a*NDIMS + i] = volume*sum;
            }
    }
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, elem_rows, mass) firstprivate(nrow, nn)
#endif
    #pragma acc parallel loop gang vector firstprivate(nn)
    for (int n=0; n<nn; ++n) {
        const int* patch = var.support.patch(n);
        const int* local = var.support.local(n);
        for (int d=0; d<NDIMS; ++d) {
            double sum = 0;
            for (int k=0; k<var.support.size(n); ++k)
                sum += elem_rows[patch[k]*nrow + local[k]*NDIMS + d];
            mass[n][d] = sum;
        }
    }
}


namespace { namespace overlap {

#ifdef THREED
using Real = long double;
#else
using Real = double;
#endif

constexpr int N = NDIMS + 1;
constexpr int MAX_VERTEX = 32;
using Point = std::array<Real, NDIMS>;
using Simplex = std::array<Point, N>;

static Real dot(const Point &a, const Point &b)
{
    Real value = 0;
    for (int d = 0; d < NDIMS; ++d) value += a[d]*b[d];
    return value;
}

template<int columns>
static bool eliminate(Real (&a)[NDIMS][columns])
{
    for (int d = 0; d < NDIMS; ++d) {
        int pivot = d;
        for (int k = d+1; k < NDIMS; ++k)
            if (std::fabs(a[k][d]) > std::fabs(a[pivot][d])) pivot = k;
        if (std::fabs(a[pivot][d]) < 16*std::numeric_limits<Real>::epsilon()) return false;
        for (int k = d; k < columns; ++k) std::swap(a[pivot][k], a[d][k]);
        const Real scale = a[d][d];
        for (int k = d; k < columns; ++k) a[d][k] /= scale;
        for (int j = 0; j < NDIMS; ++j)
            if (j != d) {
                const Real ratio = a[j][d];
                for (int k = d; k < columns; ++k) a[j][k] -= ratio*a[d][k];
            }
    }
    return true;
}

struct Shape {
    Real coefficient[N][N] = {};
    bool build(const Simplex &x)
    {
        Real a[NDIMS][2*NDIMS];
        for (int k = 0; k < NDIMS; ++k)
            for (int d = 0; d < NDIMS; ++d) {
                a[k][d] = x[k+1][d]-x[0][d];
                a[k][NDIMS+d] = k == d;
            }
        if (!eliminate(a)) return false;
        for (int j = 1; j < N; ++j) {
            for (int d = 0; d < NDIMS; ++d) {
                const Real gradient = a[d][NDIMS+j-1];
                coefficient[j][d+1] = gradient;
                coefficient[j][0] -= gradient*x[0][d];
            }
        }
        coefficient[0][0] = 1;
        for (int j = 1; j < N; ++j)
            for (int k = 0; k < N; ++k) coefficient[0][k] -= coefficient[j][k];
        return true;
    }
    Real at(int j, const Point &x) const
    {
        Real value = coefficient[j][0];
        for (int d = 0; d < NDIMS; ++d) value += coefficient[j][d+1]*x[d];
        return value;
    }
};

static Real volume(const Simplex &x)
{
    Point a, b;
    for (int d = 0; d < NDIMS; ++d) { a[d]=x[1][d]-x[0][d]; b[d]=x[2][d]-x[0][d]; }
#ifndef THREED
    return std::fabs(a[0]*b[1]-a[1]*b[0])/2;
#else
    Point c;
    for (int d = 0; d < NDIMS; ++d) c[d]=x[3][d]-x[0][d];
    return std::fabs(a[0]*(b[1]*c[2]-b[2]*c[1])+
                     a[1]*(b[2]*c[0]-b[0]*c[2])+
                     a[2]*(b[0]*c[1]-b[1]*c[0]))/6;
#endif
}

static void integrate(const Simplex &piece, const Shape &old, const Shape &current,
                      Real scale_volume, SimplexOverlap &result)
{
    const Real v = volume(piece)*scale_volume;
    if (v == 0) return;
    Real a[N][N], b[N][N], suma[N]={}, sumb[N]={};
    for (int k = 0; k < N; ++k)
        for (int j = 0; j < N; ++j) {
            a[k][j]=old.at(j,piece[k]); b[k][j]=current.at(j,piece[k]);
            suma[j]+=a[k][j]; sumb[j]+=b[k][j];
        }
    result.volume += v;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            Real value = suma[j]*sumb[i];
            for (int k = 0; k < N; ++k) value += a[k][j]*b[k][i];
            result.product[i][j] += v*value/(N*(N+1));
        }
}

#ifdef THREED
// The old simplex clipped by the half-spaces of the current one, face by face.
// Use one tolerance-offset plane for both classifying vertices and intersecting
// edges, so the clipped faces and their cap share the same boundary.
static SimplexOverlap clip(const Simplex &old, const Shape &old_shape,
                           const Shape &current_shape, const Real tolerance[N],
                           Real scale)
{
    struct Face { int count = 0; Point vertex[MAX_VERTEX] = {}; };
    struct Polyhedron { int count = 0; Face face[2*N] = {}; };
    Polyhedron poly, next;
    const int corners[N][NDIMS] = {{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    poly.count = N;
    for (int f = 0; f < N; ++f) {
        poly.face[f].count = NDIMS;
        for (int j = 0; j < NDIMS; ++j) poly.face[f].vertex[j] = old[corners[f][j]];
    }
    Face cap, clipped;
    auto append = [](Face &face, const Point &point) {
        if (face.count == MAX_VERTEX)
            die(EXIT_INTERNAL_ASSERT,"Simplex clip exceeds its face vertex bound.");
        face.vertex[face.count++] = point;
    };
    auto add_to_cap = [&](const Point &point) {
        auto end = cap.vertex+cap.count;
        if (std::find(cap.vertex,end,point) == end) append(cap,point);
    };
    for (int plane = 0; plane < N; ++plane) {
        next.count = 0;
        cap.count = 0;
        bool inside = false, outside = false;
        for (int f = 0; f < poly.count; ++f) {
            const Face &face = poly.face[f];
            Real value[MAX_VERTEX];
            for (int j = 0; j < face.count; ++j) {
                const Real distance = current_shape.at(plane,face.vertex[j]);
                value[j] = distance+tolerance[plane];
                inside |= distance > tolerance[plane];
                outside |= value[j] < 0;
            }
            clipped.count = 0;
            for (int j = 0; j < face.count; ++j) {
                const int k = (j+1)%face.count;
                const bool keep_j = value[j] >= 0;
                if (keep_j) append(clipped,face.vertex[j]);
                if (keep_j == (value[k] >= 0)) continue;
                const int kept = keep_j ? j : k;
                const int removed = keep_j ? k : j;
                if (value[kept] == 0) {
                    add_to_cap(face.vertex[kept]);
                    continue;
                }
                const Real t = value[kept]/(value[kept]-value[removed]);
                Point crossing;
                // Both faces sharing this edge interpolate from the kept end.
                for (int d = 0; d < NDIMS; ++d)
                    crossing[d] = face.vertex[kept][d]+t*(face.vertex[removed][d]-face.vertex[kept][d]);
                append(clipped,crossing);
                add_to_cap(crossing);
            }
            if (clipped.count >= NDIMS) next.face[next.count++] = clipped;
        }
        if (!outside) continue;
        if (!inside) return {};
        if (cap.count >= NDIMS) {
            Point center{}, normal, u{}, v;
            for (int k = 0; k < cap.count; ++k)
                for (int d = 0; d < NDIMS; ++d) center[d] += cap.vertex[k][d]/cap.count;
            for (int d = 0; d < NDIMS; ++d) normal[d] = current_shape.coefficient[plane][d+1];
            const Real norm = std::sqrt(dot(normal,normal));
            for (int d = 0; d < NDIMS; ++d) normal[d] /= norm;
            int axis = 0;
            for (int d = 1; d < NDIMS; ++d)
                if (std::fabs(normal[d]) < std::fabs(normal[axis])) axis = d;
            u[(axis+1)%NDIMS] = normal[(axis+2)%NDIMS];
            u[(axis+2)%NDIMS] = -normal[(axis+1)%NDIMS];
            const Real length = std::sqrt(dot(u,u));
            for (int d = 0; d < NDIMS; ++d) u[d] /= length;
            for (int d = 0; d < NDIMS; ++d)
                v[d] = normal[(d+1)%NDIMS]*u[(d+2)%NDIMS]-normal[(d+2)%NDIMS]*u[(d+1)%NDIMS];
            std::pair<Real, Point> ordered[MAX_VERTEX];
            for (int k = 0; k < cap.count; ++k) {
                const Point &point = cap.vertex[k];
                Point delta;
                for (int d = 0; d < NDIMS; ++d) delta[d] = point[d]-center[d];
                ordered[k] = {std::atan2(dot(v,delta),dot(u,delta)), point};
            }
            std::sort(ordered,ordered+cap.count,
                      [](const auto &a, const auto &b) { return a.first < b.first; });
            for (int k = 0; k < cap.count; ++k) cap.vertex[k] = ordered[k].second;
            if (next.count == 2*N)
                die(EXIT_INTERNAL_ASSERT,"Simplex clip exceeds its face bound.");
            next.face[next.count++] = cap;
        }
        poly = next;
        if (!poly.count) return {};
    }
    Point center{};
    int count = 0;
    for (int f = 0; f < poly.count; ++f)
        for (int j = 0; j < poly.face[f].count; ++j) {
            ++count;
            for (int d = 0; d < NDIMS; ++d) center[d] += poly.face[f].vertex[j][d];
        }
    if (!count) return {};
    for (int d = 0; d < NDIMS; ++d) center[d] /= count;
    SimplexOverlap result;
    const Real scale_volume = scale*scale*scale;
    for (int f = 0; f < poly.count; ++f) {
        const Face &face = poly.face[f];
        Point midpoint{};
        for (int j = 0; j < face.count; ++j)
            for (int d = 0; d < NDIMS; ++d) midpoint[d] += face.vertex[j][d]/face.count;
        for (int j = 0; j < face.count; ++j) {
            const Simplex piece = {center,midpoint,face.vertex[j],face.vertex[(j+1)%face.count]};
            integrate(piece,old_shape,current_shape,scale_volume,result);
        }
    }
    return result;
}
#endif

static SimplexOverlap intersect(const Simplex &source, const Simplex &target)
{
    SimplexOverlap result;
    Real scale = 0;
#ifdef THREED
    Real span[NDIMS];
#endif
    for (int d = 0; d < NDIMS; ++d) {
        Real alo=source[0][d], ahi=alo, blo=target[0][d], bhi=blo;
        for (int j = 1; j < N; ++j) {
            alo=std::min(alo,source[j][d]); ahi=std::max(ahi,source[j][d]);
            blo=std::min(blo,target[j][d]); bhi=std::max(bhi,target[j][d]);
        }
        if (bhi <= alo || ahi <= blo) return result;
        scale=std::max(scale,ahi-alo);
#ifdef THREED
        span[d]=std::max(ahi-alo,bhi-blo);
#endif
    }
    Simplex old, current;
    for (int j = 0; j < N; ++j)
        for (int d = 0; d < NDIMS; ++d) {
            old[j][d]=(source[j][d]-source[0][d])/scale;
            current[j][d]=(target[j][d]-source[0][d])/scale;
        }
    Shape old_shape, current_shape;
    if (!old_shape.build(old) || !current_shape.build(current))
        die(EXIT_MESH_QUALITY, "Degenerate simplex in conservative remapping.");
#ifdef THREED
    // The inputs are doubles. Scale the coordinate tolerance by the
    // local extent of the simplex pair in each direction.
    constexpr Real eps = 128*std::numeric_limits<double>::epsilon();
    Real margin[NDIMS];
    for (int d = 0; d < NDIMS; ++d) margin[d] = eps*(span[d]/scale);
    Real tolerance[N];
    for (int p = 0; p < N; ++p) {
        tolerance[p] = eps;
        for (int d = 0; d < NDIMS; ++d)
            tolerance[p] += margin[d]*std::fabs(current_shape.coefficient[p][d+1]);
    }
    return clip(old,old_shape,current_shape,tolerance,scale);
#else
    Point normal[2*N]; Real constant[2*N];
    for (int p = 0; p < 2*N; ++p) {
        const Shape &shape = p < N ? old_shape : current_shape;
        Real norm2=0;
        for (int d = 0; d < NDIMS; ++d) {
            normal[p][d]=shape.coefficient[p%N][d+1]; norm2+=normal[p][d]*normal[p][d];
        }
        const Real norm=std::sqrt(norm2);
        for (int d = 0; d < NDIMS; ++d) normal[p][d]/=norm;
        constant[p]=shape.coefficient[p%N][0]/norm;
    }
    constexpr Real eps=128*std::numeric_limits<Real>::epsilon();
    Point vertices[MAX_VERTEX]; int count=0;
    auto candidate = [&](const int *planes) {
        Real a[NDIMS][NDIMS+1]; Point x;
        for (int k = 0; k < NDIMS; ++k) {
            for (int d = 0; d < NDIMS; ++d) a[k][d]=normal[planes[k]][d];
            a[k][NDIMS]=-constant[planes[k]];
        }
        if (!eliminate(a)) return;
        for (int d = 0; d < NDIMS; ++d) x[d] = a[d][NDIMS];
        for (int p = 0; p < 2*N; ++p) if (constant[p]+dot(normal[p],x) < -eps) return;
        for (int k = 0; k < count; ++k) {
            Real distance2=0;
            for (int d = 0; d < NDIMS; ++d) distance2+=(x[d]-vertices[k][d])*(x[d]-vertices[k][d]);
            if (distance2 < 64*eps*eps) return;
        }
        if (count == MAX_VERTEX)
            die(EXIT_INTERNAL_ASSERT, "Simplex intersection exceeds its vertex bound.");
        vertices[count++]=x;
    };
    for (int i = 0; i < 2*N; ++i)
        for (int j = i+1; j < 2*N; ++j) {
            const int planes[NDIMS]={i,j}; candidate(planes);
        }
    if (count < N) return result;
    Point center{};
    for (int k = 0; k < count; ++k)
        for (int d = 0; d < NDIMS; ++d) center[d]+=vertices[k][d]/count;
    Real scale_volume=1;
    for (int d = 0; d < NDIMS; ++d) scale_volume*=scale;
    int order[MAX_VERTEX];
    Real angle[MAX_VERTEX];
    for (int k = 0; k < count; ++k) {
        order[k] = k;
        angle[k] = std::atan2(vertices[k][1]-center[1],vertices[k][0]-center[0]);
    }
    std::sort(order,order+count,[&](int a,int b) { return angle[a] < angle[b]; });
    for (int k = 0; k < count; ++k) {
        const Simplex piece={center,vertices[order[k]],vertices[order[(k+1)%count]]};
        integrate(piece,old_shape,current_shape,scale_volume,result);
    }
    return result;
#endif
}

} } // namespace overlap

SimplexOverlap simplex_overlap(ConstArrayIndirectAccessor old_coordinate,
                               ConstArrayIndirectAccessor new_coordinate)
{
    overlap::Simplex old, current;
    for (int j = 0; j < NODES_PER_ELEM; ++j)
        for (int d = 0; d < NDIMS; ++d) {
            old[j][d] = old_coordinate[j][d];
            current[j][d] = new_coordinate[j][d];
        }
    return overlap::intersect(old, current);
}
