#include <algorithm>
#if defined(ACC) && defined(_OPENACC)
#include <cuda_runtime.h>
#endif
#include <numeric>
#include <array>
#include <cstdint>
#include <climits>
#include <cmath>
#include <limits>
#include <iostream>
#include <map>
#include <memory>
#include <optional>

#include "constants.hpp"
#include "parameters.hpp"
#include "mpi_simulation.hpp"
#include "matprops.hpp"
#include "utils.hpp"
#include "geometry.hpp"
#include "remesh-scratch.hpp"
#include "field_table.hpp"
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
    const Param& param, double bulk, double shear)
{
    return param.control.mass_scaling_reference_speed == mass_scaling_speed_bulk ? bulk : shear;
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

#if defined(ACC) && defined(USEMPI)
    // Restart uses the management CPU, motion uses the device. Make the
    // order of contractions and the final scaling the same on both.
    const double a = std::fma(y23,z12,-y12*z23);
    const double b = std::fma(y01,z23,-y23*z01);
    const double c = std::fma(y12,z01,-y01*z12);
    return std::fma(x23,c,std::fma(x12,b,x01*a)) * (1./6.);
#else
    return (x01*(y23*z12 - y12*z23) +
            x12*(y01*z23 - y23*z01) +
            x23*(y12*z01 - y01*z12)) / 6;
#endif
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
#if defined(ACC) && defined(USEMPI)
    // Match the contraction on root and on the moving device mesh.
    return std::fabs(std::fma(ab0,ac1,-ab1*ac0)) / 2;
#else
    return std::fabs(ab0*ac1 - ab1*ac0) / 2;
#endif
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

double compute_area_facet(ConstArrayIndirectAccessor coord)
{
    ConstArrayAccessor a = coord[0];
    ConstArrayAccessor b = coord[1];

#ifndef THREED
    return std::fabs(a[0]-b[0]);
#else
    ConstArrayAccessor c = coord[2];

    return triangle_area2d(a, b, c);
#endif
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

void update_volume(const Variables &var)
{
    MARK_CALL(var);
    compute_volume(*var.coord, *var.connectivity, *var.volume);
}

void update_element_volumes(Variables &var)
{
    MARK_CALL(var);
    std::swap(var.volume, var.volume_old);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Volume, var)) return;
#endif
    compute_volume(*var.coord, *var.connectivity, *var.volume, mpi_element_end(var));
}

static void lump_element_values(const Variables &var, double_vec &nodal, double_vec &weighted)
{
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);
    mpi_sync(var, weighted, MpiEntity::Element);

#ifndef ACC
    #pragma omp parallel for default(none)      \
        shared(var,nodal,weighted) firstprivate(mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_nb,mpi_ne)
    for (int n=mpi_nb; n<mpi_ne;n++) {
        const int npatch = var.support.size(n);
        const int* patch = var.support.patch(n);
        double acc = 0.;
        for (int i=0; i<npatch; ++i)
            acc += weighted[patch[i]];
        nodal[n] = acc / (*var.volume_n)[n];
    }
}

void project_wave_field_to_nodes(const Variables &var, double_vec &weighted)
{
    lump_element_values(var,*var.ntmp,weighted);
    mpi_sync(var,*var.ntmp,MpiEntity::Node);
}

void compute_dvoldt(const Variables &var, double_vec &dvoldt, double_vec &etmp)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Dvoldt, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);

    PROFILE_RANGE(__FUNCTION__);
    /* dvoldt is the volumetric strain rate, weighted by the element volume,
     * lumped onto the nodes.
     */
//    std::fill_n(dvoldt.begin(), var.nnode, 0);

#ifndef ACC
    #pragma omp parallel for default(none)      \
        shared(var, etmp) firstprivate(mpi_eb,mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee)
    for (int e=mpi_eb; e<mpi_ee;e++) {
        ConstTensorAccessor strain_rate = (*var.strain_rate)[e];
        // TODO: try another definition:
        // dj = (volume[e] - volume_old[e]) / volume_old[e] / dt
        double dj = trace(strain_rate);
        etmp[e] = dj * (*var.volume)[e];
    }

    lump_element_values(var,dvoldt,etmp);
    // std::cout << "dvoldt:\n";
    // print(std::cout, dvoldt);
    // std::cout << "\n";
}


void compute_edvoldt(const Variables &var, double_vec &dvoldt,
                     double_vec &edvoldt)
{
    MARK_CALL(var);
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
        edvoldt[e] = element_mean((*var.connectivity)[e],dvoldt);
    }
    // std::cout << "edvoldt:\n";
    // print(std::cout, edvoldt);
    // std::cout << "\n";
}


void NMD_stress(const Variables &var, tensor_t& stress, double_vec &dp_nd, double_vec &etmp,
                double_vec *stressyy)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Nmd, var, stressyy ? 1 : 0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);

    PROFILE_RANGE(__FUNCTION__);
    // dp_nd is the pressure change, weighted by the element volume,
    // lumped onto the nodes.

#ifndef ACC
    #pragma omp parallel for default(none) shared(var,etmp) firstprivate(mpi_eb,mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee)
    for (int e=mpi_eb; e<mpi_ee;e++) {
        etmp[e] = (*var.dpressure)[e] * (*var.volume)[e];
    }

    lump_element_values(var,dp_nd,etmp);

    // dp_el is the averaged (i.e. smoothed) dp_nd on the element.
    mpi_sync(var, dp_nd, MpiEntity::Node);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, dp_nd, stress, stressyy) \
        firstprivate(mpi_eb,mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        firstprivate(mpi_eb,mpi_ee)
    for (int e=mpi_eb; e<mpi_ee; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double dp = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            int n = conn[i];
            dp += dp_nd[n];
        }
        double dp_el = dp / NODES_PER_ELEM;

        TensorAccessor s = stress[e];
        const double dp_orig = (*var.dpressure)[e];
        const double ddp = (dp_el - dp_orig) / (stressyy ? NDIMS + 1 : NDIMS);
        for (int i=0; i<NDIMS; ++i)
            s[i] += ddp;
        if (stressyy) (*stressyy)[e] += ddp;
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

void SurfaceTopo::build(const Param& param, const Variables& var, bool elev_only, bool water_depth)
{
    const double sea_level = param.control.surf_base_level;
    on = false;
    atten = false;
    x.clear();
    z.clear();
    heff.clear();
    mg = ndg = 0;
#ifdef THREED
    mgy = 0;
    gh.clear();
#endif
#ifndef THREED
    // Source the top nodes from var.bnodes[iboundz1] (valid in the init, restart
    // AND remesh flows -- surfinfo.top_nodes' x-sort is only refreshed at remesh).
    // Sort a local copy by x: nodes move with the Lagrangian mesh between remeshes.
    const int_vec& top = *var.bnodes[iboundz1];
    const int ntop = top.size();
    if (ntop < 2) return;
    int_vec order(top);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        return (*var.coord)[a][0] < (*var.coord)[b][0];
    });
    x.resize(ntop);
    z.resize(ntop);
    bool wet = false;
    double rock_hmax = 0.0;   // the rock relief, for the depth extent of a water table
    for (int i = 0; i < ntop; ++i) {
        x[i] = (*var.coord)[order[i]][0];
        z[i] = (*var.coord)[order[i]][NDIMS-1];
        rock_hmax = std::max(rock_hmax, std::abs(z[i]));
        if (water_depth) {
            z[i] = std::max(sea_level - z[i], 0.0);
            wet = wet || z[i] > 0.0;
        }
    }
    if (water_depth && !wet) return;
    on = true;

    if (elev_only) return;

    // Attenuation table: resample z_surf onto a uniform grid (Nyquist for the
    // surface nodes, capped), take its DCT-I cosine series, and tabulate
    //     h_eff(x_i, d_j) = sum_m w_m a_m e^{-k_m d_j} cos(k_m (x_i - x0))
    // (w halves the end modes -- the DCT-I inverse convention). Cost ~ mg^2*ndg
    // multiply-adds once per build; queries are O(1) bilinear lookups.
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
    x0g = x.front();
    Lg  = x.back() - x.front();
    if (Lg <= 0.0) return;
    // NG_MIN = 65 costs ~0.3 Mflop with ND below, NG_MAX = 257 ~4.3 Mflop.
    // Depth rows, sqrt-spaced so they crowd the surface where the high-k modes
    // die. Cost is only linear in ND, so this one is untuned -- cheap to raise.
    const int ND = NDG;
    int M = 2 * (ntop - 1) + 1;                 // >= Nyquist for the node spacing
    if (M < NG_MIN) M = NG_MIN;
    if (M > NG_MAX) M = NG_MAX;
    mg = M;
    ndg = ND;
    double_vec s;
    const double hmax = sample_profile(s);
    // The deepest element depth below any surface. A water table is read at the depth below the
    // rock surface, so it reaches as deep as the rock relief does, not the water.
    dmax = param.mesh.zlength + (water_depth ? rock_hmax : hmax);
    tabulate();
#else  // THREED
    // ----------------------------------------------------------------
    // 3-D: rasterize the triangulated top boundary onto a uniform (x,y)
    // grid, then tabulate the attenuated load via a separable 2-D DCT-I
    // with kernel e^{-|k| d}, |k| = pi*sqrt((m/Lx)^2 + (n/Ly)^2). Same
    // lifecycle as 2-D: derived data, rebuilt from the current mesh on
    // every build.
    // ----------------------------------------------------------------
    const int_vec& top = *var.bnodes[iboundz1];
    if (top.size() < 3) return;
    const std::vector< std::pair<int,int> >& facets = *var.bfacets[iboundz1];
    const int nfacet = facets.size();
    if (nfacet < 1) return;

    double xmin = std::numeric_limits<double>::max(), xmax = -xmin;
    double ymin = xmin, ymax = -xmin;
    for (std::size_t i = 0; i < top.size(); ++i) {
        const double xi = (*var.coord)[top[i]][0];
        const double yi = (*var.coord)[top[i]][1];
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
    // NG_MIN = 33 costs ~2 Mflop with ND below, NG_MAX = 97 ~6e7 flop.
    int M = 2 * (int)std::ceil(std::sqrt((double)top.size())) + 1;
    if (M < NG_MIN) M = NG_MIN;
    if (M > NG_MAX) M = NG_MAX;
    mg = M; mgy = M;
    const double dxg = Lg / (M - 1), dyg = Lyg / (M - 1);
    // which grid points carry a value: a mask, not NaN marks, which -ffinite-math-only may not
    // tell from numbers
    gh.assign((size_t)M * M, 0.0);
    std::vector<char> hit((size_t)M * M, 0);
    // Facets sharing an edge can both cover a grid point, since the barycentric test
    // carries a tolerance, so the value left there is whichever facet wrote it last:
    // an order-dependent result, and the reason this rasterization stays serial.
    for (int fi = 0; fi < nfacet; ++fi) {
        const int e = facets[fi].first;
        const int f = facets[fi].second;
        double px[NODES_PER_FACET], py[NODES_PER_FACET], pz[NODES_PER_FACET];
        for (int k = 0; k < NODES_PER_FACET; ++k) {
            const int n = (*var.connectivity)[e][NODE_OF_FACET[f][k]];
            px[k] = (*var.coord)[n][0];
            py[k] = (*var.coord)[n][1];
            pz[k] = (*var.coord)[n][2];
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
                hit[(size_t)gi * M + gj] = 1;
            }
        }
    }
    // Fill grid points the rasterization missed (hull-edge roundoff): nearest valid
    // value along each row, then along each column for fully-missed rows.
    auto fill = [&](std::size_t k, bool &have, double &last) {
        if (hit[k]) { last = gh[k]; have = true; }
        else if (have) { gh[k] = last; hit[k] = 1; }
    };
    for (int gi = 0; gi < M; ++gi) {
        bool have = false;
        double last = 0;
        for (int gj = 0; gj < M; ++gj) fill((size_t)gi * M + gj, have, last);
        have = false;
        for (int gj = M - 1; gj >= 0; --gj) fill((size_t)gi * M + gj, have, last);
    }
    for (int gj = 0; gj < M; ++gj) {
        bool have = false;
        double last = 0;
        for (int gi = 0; gi < M; ++gi) fill((size_t)gi * M + gj, have, last);
        have = false;
        for (int gi = M - 1; gi >= 0; --gi) fill((size_t)gi * M + gj, have, last);
    }
    double hmax = 0.0, rock_hmax = 0.0;
    for (std::size_t i = 0; i < gh.size(); ++i) {
        if (!hit[i]) { gh.clear(); return; }   // no surface data at all: stay off
        rock_hmax = std::max(rock_hmax, std::abs(gh[i]));
        if (water_depth) gh[i] = std::max(sea_level - gh[i], 0.0);
        hmax = std::max(hmax, std::abs(gh[i]));
    }
    if (water_depth && hmax == 0.0) { gh.clear(); return; }   // dry: stay off
    on = true;

    if (elev_only) return;

    // deepest element depth below any surface; for a water table, below the rock surface, as in 2-D
    dmax = param.mesh.zlength + (water_depth ? rock_hmax : hmax);
    ndg = NDG;                                  // depth rows, as in the 2-D branch
    tabulate();
#endif
}

#ifndef THREED
double SurfaceTopo::sample_profile(double_vec& s) const
{
    int M = mg;               // not const: gcc 8 refuses a const variable in shared()
    const int M_nyquist = 2 * (static_cast<int>(x.size()) - 1) + 1;
    s.assign(M, 0.0);
    double hmax = 0.0;
    // Cell-average only where the cap made the grid coarser than the nodes:
    // at or above Nyquist there is nothing to alias, and point sampling keeps
    // the reference field of every such mesh unchanged. Where it does average,
    // hmax -- and so dmax, the table's depth extent -- follows the resampled
    // profile rather than the node maximum.
    const bool antialias = (M_nyquist > M);
    const double dxg = Lg / (M - 1);
    // The members and member calls this loop needs, reached through locals instead of the
    // implicit this. nvc++ answers a class member inside default(none) by ignoring the
    // clause outright ("ignoring default(none): class member has been declared SHARED"),
    // which silently stops it checking the whole region; g++ accepts it and says nothing.
    // Naming everything keeps the clause doing its job on both.
    const double x0 = x0g, L = Lg;
    const SurfaceTopo& topo = *this;
    #pragma omp parallel for default(none) \
        shared(s, M, topo) firstprivate(dxg, antialias, x0, L) reduction(max:hmax)
    for (int i = 0; i < M; ++i) {
        const double xi = x0 + L * i / (M - 1);
        if (antialias) {
            // The DCT-I samples include both endpoints, so the end cells are half
            // as wide as the interior ones.
            s[i] = topo.elev_avg(std::max(xi - 0.5 * dxg, x0),
                                 std::min(xi + 0.5 * dxg, x0 + L));
        }
        else {
            const double q[NDIMS] = {xi, 0.0};
            s[i] = topo.elev(q);
        }
        hmax = std::max(hmax, std::abs(s[i]));
    }
    return hmax;
}
#endif

void SurfaceTopo::tabulate()
{
    int M = mg;               // not const: gcc 8 refuses a const variable in shared()
    const int ND = ndg;
#ifndef THREED
    double_vec s;
    sample_profile(s);
    heff.assign((size_t)M * ND, 0.0);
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
        shared(s, a, am, cmiT, M) firstprivate(ND, pn)
    {
        // DCT-I forward: a_m = 2/(M-1) * sum''_i s_i cos(pi m i/(M-1))  (half ends)
        #pragma omp for
        for (int m = 0; m < M; ++m) {
            double sum = 0.5 * (s[0] + ((m % 2) ? -s[M-1] : s[M-1]));
            for (int i = 1; i < M - 1; ++i)
                sum += s[i] * portable::cos(pn * m * i);
            a[m] = 2.0 * sum / (M - 1);
        }
        #pragma omp for
        for (int i = 0; i < M; ++i) {
            for (int m = 0; m < M; ++m)
                cmiT[(size_t)i * M + m] = portable::cos(pn * m * i);
        }
        // e^{-k_m d_j}, folded together with the DCT-I end weights
        #pragma omp for
        for (int m = 0; m < M; ++m) {
            const double w = (m == 0 || m == M - 1) ? 0.5 : 1.0;
            for (int j = 0; j < ND; ++j) {
                const double u = double(j) / (ND - 1);
                const double d = dmax * u * u;
                am[(size_t)m * ND + j] = w * a[m] * portable::exp(-(M_PI * m / Lg) * d);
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
#else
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
    double_vec cmi((size_t)M * M);
    double_vec T((size_t)M * M, 0.0), A((size_t)M * M, 0.0);
    heff.assign((size_t)M * M * ND, 0.0);
    #pragma omp parallel default(none) \
        shared(cmi, T, A, M) firstprivate(ND, pn)
    {
        #pragma omp for
        for (int m = 0; m < M; ++m) {
            for (int i = 0; i < M; ++i)
                cmi[(size_t)m * M + i] = portable::cos(pn * m * i);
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
        // The depths share nothing once A is built, so each is done start to finish
        // by one thread -- hence a B/U scratch pair per thread, declared here and
        // built once on entry. dynamic: the pass over n skips modes that have already
        // decayed, so the deeper the tabulated depth the cheaper it is.
        double_vec B((size_t)M * M), U((size_t)M * M);
        #pragma omp for schedule(dynamic)
        for (int l = 0; l < ND; ++l) {
            const double u = double(l) / (ND - 1);
            const double d = dmax * u * u;
            for (int m = 0; m < M; ++m) {
                for (int n = 0; n < M; ++n) {
                    const double km = M_PI * m / Lg, kn = M_PI * n / Lyg;
                    const double wm = (m == 0 || m == M - 1) ? 0.5 : 1.0;
                    const double wn = (n == 0 || n == M - 1) ? 0.5 : 1.0;
                    B[(size_t)m * M + n] = wm * wn * A[(size_t)m * M + n]
                                         * portable::exp(-std::sqrt(km*km + kn*kn) * d);
                }
            }
            // inverse, pass over n: U[m][j] = sum_n B[m][n] cos(pn n j)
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
#endif
    atten = true;
}

#ifndef THREED
void SurfaceTopo::build_elev(const Param& param, const Variables& var)
{
    const int ntop = var.surfinfo.ntop;
    if (ntop < 2) {
        build(param, var, true);
        return;
    }
    on = false;
    atten = false;
    x.resize(ntop);
    z.resize(ntop);
    double* xs = x.data();
    double* zs = z.data();
#ifndef ACC
    #pragma omp parallel for if(ntop >= min_threaded_loop) default(none) shared(var) firstprivate(ntop, xs, zs)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(ntop)
    for (int i = 0; i < ntop; ++i) {
        const int n = (*var.surfinfo.top_nodes)[i];
        xs[i] = (*var.coord)[n][0];
        zs[i] = (*var.coord)[n][NDIMS-1];
    }
    // Nodes at one x count as unsorted too: build() alone decides their order.
    int unsorted = 0;
#ifndef ACC
    #pragma omp parallel for if(ntop >= min_threaded_loop) default(none) firstprivate(ntop, xs) reduction(+:unsorted)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(ntop) \
        reduction(+:unsorted)
    for (int i = 1; i < ntop; ++i)
        unsorted += !(xs[i-1] < xs[i]);
    #pragma acc wait
    if (unsorted)
        build(param, var, true);
    else
        on = true;
}
#endif

double SurfaceTopo::elev(const double* p) const
{
    if (!on) return 0.0;
#ifndef THREED
    const double xq = p[0];
    if (xq <= x.front()) return z.front();
    if (xq >= x.back())  return z.back();
    // The first i with x[i] > xq, as std::upper_bound finds it; written out
    // because device code calls this (iterator algorithms are not safe there).
    std::size_t lo = 0, hi = x.size();
    while (lo < hi) {
        const std::size_t mid = lo + (hi - lo) / 2;
        if (xq < x[mid]) hi = mid;
        else lo = mid + 1;
    }
    const std::size_t i = lo;
    const double dx = x[i] - x[i-1];
    if (dx <= 0.0) return z[i];   // coincident nodes (degenerate surface): no interpolation
    return z[i-1] + (z[i] - z[i-1]) * (xq - x[i-1]) / dx;
#else
    double tx = (p[0] - x0g) / Lg * (mg - 1);
    if (tx < 0.0) tx = 0.0;
    if (tx > mg - 1) tx = mg - 1;
    int i = (int)tx;
    if (i > mg - 2) i = mg - 2;
    const double fx = tx - i;
    double ty = (p[1] - y0g) / Lyg * (mgy - 1);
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
double SurfaceTopo::elev_avg(double xa, double xb) const
{
    if (!on) return 0.0;
    const double len = xb - xa;
    if (len <= 0.0) {
        const double q[NDIMS] = {xa, 0.0};
        return elev(q);
    }
    // Trapezoid over every profile segment clipped to [xa, xb]: exact, because
    // elev() is linear between surface nodes and clamped constant outside them.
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
    double tx = (p[0] - x0g) / Lg * (mg - 1);
    if (tx < 0.0) tx = 0.0;
    if (tx > mg - 1) tx = mg - 1;
    int i = (int)tx;
    if (i > mg - 2) i = mg - 2;
    const double fx = tx - i;
    if (d < 0.0) d = 0.0;
    if (d > dmax) d = dmax;
    double tu = std::sqrt(d / dmax) * (ndg - 1);
    int l = (int)tu;
    if (l > ndg - 2) l = ndg - 2;
    const double fu = tu - l;
#ifndef THREED
    const double* r0 = &heff[(size_t)i * ndg + l];
    const double* r1 = r0 + ndg;
    return (1.0 - fx) * ((1.0 - fu) * r0[0] + fu * r0[1])
         + fx         * ((1.0 - fu) * r1[0] + fu * r1[1]);
#else
    double ty = (p[1] - y0g) / Lyg * (mgy - 1);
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
    const double zq = p[NDIMS-1];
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

void SurfaceReference::build(const Param& param, const Variables& var)
{
    // The relief's load is attenuated with depth: the full (columnar) load at every depth would
    // carry its horizontal gradient rho0 g dh/dx to the base, with no shear stress to balance it.
    rock.build(param, var);
    // The water that bc.has_water_loading puts on the surface loads it as the relief does.
    if (param.bc.has_water_loading)
        water.build(param, var, /*elev_only=*/false, /*water_depth=*/true);
}

double SurfaceReference::pressure(const Param& param, const double* p) const
{
    double ref = ref_pressure(param, rock.zeff(p));
    if (water.on) {
        // The water depth above the surface, attenuated with the depth below it as zeff()
        // attenuates the relief.
        const double d = rock.elev(p) - p[NDIMS-1];
        ref += param.bc.sea_water_density * param.control.gravity
               * ((water.atten && d > 0.0) ? water.heff_at(p, d) : water.elev(p));
    }
    return ref;
}

void SurfaceTopo::pack(double_vec& out) const
{
    const auto put = [&](const double_vec& v) {
        out.push_back(static_cast<double>(v.size()));
        out.insert(out.end(), v.begin(), v.end());
    };
    out.insert(out.end(), {double(on), double(atten), double(mg), double(ndg), x0g, Lg, dmax});
    put(x);
    put(z);
#ifdef THREED
    out.insert(out.end(), {double(mgy), y0g, Lyg});
    put(gh);
#endif
}

const double* SurfaceTopo::unpack(const double* p, const double* end)
{
    const auto need = [&](std::size_t n) {
        if (n > static_cast<std::size_t>(end - p))
            die(EXIT_IO_RESTART, "Truncated surface reference in the checkpoint or MPI state.");
    };
    const auto take = [&](double_vec& v) {
        need(1);
        const std::size_t n = static_cast<std::size_t>(*p++);
        need(n);
        v.assign(p, p + n);
        p += n;
    };
    need(7);
    on = p[0] != 0;
    atten = p[1] != 0;
    mg = static_cast<int>(p[2]);
    ndg = static_cast<int>(p[3]);
    x0g = p[4];
    Lg = p[5];
    dmax = p[6];
    p += 7;
    take(x);
    take(z);
#ifdef THREED
    need(3);
    mgy = static_cast<int>(p[0]);
    y0g = p[1];
    Lyg = p[2];
    p += 3;
    take(gh);
#endif
    heff.clear();   // not stored: SurfaceReference::unpack() rebuilds it from the profile
    return p;
}

double_vec SurfaceReference::pack() const
{
    double_vec out;
    rock.pack(out);
    water.pack(out);
    return out;
}

void SurfaceReference::unpack(const double_vec& packed)
{
    const double* end = packed.data() + packed.size();
    if (water.unpack(rock.unpack(packed.data(), end), end) != end)
        die(EXIT_IO_RESTART, "Surface reference of the wrong size in the checkpoint or MPI state.");
    // The tables, from the profile and the grid as build() made them, so bit for bit.
    for (SurfaceTopo* t : {&rock, &water}) {
        if (!t->atten) continue;
#ifdef THREED
        const bool profile = t->mgy == t->mg && t->gh.size() == std::size_t(t->mg) * t->mgy;
#else
        const bool profile = t->x.size() >= 3 && t->z.size() == t->x.size();
#endif
        if (!t->on || t->mg < SurfaceTopo::NG_MIN || t->mg > SurfaceTopo::NG_MAX ||
            t->ndg != SurfaceTopo::NDG || !profile)
            die(EXIT_IO_RESTART, "Inconsistent surface reference in the checkpoint or MPI state.");
        t->tabulate();
    }
}

void update_ref_pressure_e(const Param &param, const Variables &var, double_vec &ref_pressure_e)
{
    SurfaceReference surface;
    surface.build(param, var);
    update_ref_pressure_e(param, var, surface, ref_pressure_e);
}

void update_ref_pressure_e(const Param &param, const Variables &var,
                           const SurfaceReference &surface, double_vec &ref_pressure_e)
{
    MARK_CALL_IF(&ref_pressure_e == var.ref_pressure_e, var);
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // A host loop: it runs once per frame write, remesh or restart, so it needs no device copy of
    // the local surface.
    #pragma acc wait
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, surface, ref_pressure_e)
#endif
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double c[NDIMS] = {0.0};
        for (int k = 0; k < NODES_PER_ELEM; ++k)
            for (int d = 0; d < NDIMS; ++d)
                c[d] += (*var.coord)[conn[k]][d];
        for (int d = 0; d < NDIMS; ++d)
            c[d] /= NODES_PER_ELEM;
        ref_pressure_e[e] = surface.pressure(param, c);
    }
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
        const double lde0 = portable::log10(param.mesh.remesh_deborah_min);
        const double lde1 = portable::log10(param.mesh.remesh_deborah_max);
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
            double t = (portable::log10(t_maxwell / dt_remesh) - lde0) / (lde1 - lde0);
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

    const double weight = param.mat.fluid_rho0 * param.control.gravity;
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
        if (lagged) excess[n] += (*var.pending_pressure_drop)[n];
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
                          const SurfaceReference &surface, RemeshScratch &rs)
{
    MARK_CALL(var);
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Transfer the stress relative to the reference pressure (rock and loading water) and excess
    // pore load.
    // This removes the depth dependence for nearest-neighbor interpolation
    // and reduces extrapolation error in the SPR fit at the surface.
    const double_vec *pore_excess = remesh_pore_excess(param, var);
    double_vec *spr_p_ref_old = rs.spr_p_ref_old.get();
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, surface, spr_p_ref_old, pore_excess)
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
        const double reference = surface.pressure(param, c);
        double p_ref_old = reference;
        if (pore_excess) p_ref_old += remesh_pore_load<false>(var, *pore_excess, e);
        TensorAccessor s = (*var.stress)[e];
        // Shift diagonal components: add p_ref so stress becomes small deviatoric
        for (int d = 0; d < NDIMS; ++d) s[d] += p_ref_old;

        if (param.mat.is_plane_strain)
            (*var.stressyy)[e] += p_ref_old;

        // The new topo table can change the reference even at untouched elements.
        (*spr_p_ref_old)[e] = reference;
    }

    #pragma acc wait

}


void spr_elem_to_node(const Param &param, const Variables &var,
                      const tensor_t &stress, const double_vec *stressyy,
                      tensor_t *stress_n, double_vec *stressyy_n)
{
    MARK_CALL(var);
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

static void spr_node_to_elem(const Param &param, const Variables &var,
                             const SurfaceReference &surface, const RemeshScratch &rs,
                             tensor_t *stress_n, const double_vec *stressyy_n,
                             const double_vec *pore_excess, tensor_t *stress, double_vec *stressyy)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Use the new-mesh surface table shared with restore_stress_from_ref().

    // Pin the top-boundary nodal stress before averaging back to elements: the SPR
    // patch fit is one-sided at surface nodes, its least reliable spot, while the
    // traction there is known exactly -- sigma.n = -p_water n, mirroring the load
    // apply_stress_bcs puts on this boundary. The pore load at these nodes
    // is added below with the receiving element's Biot coefficient.
    const double sea_level = param.control.surf_base_level;
    const double rho_w_g = param.bc.has_water_loading
                         ? param.bc.sea_water_density * param.control.gravity : 0.0;
    const double_vec *spr_blend_weight = rs.spr_blend_weight.get();
    const int_vec *remesh_is_changed = rs.remesh_is_changed.get();
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, surface, stress_n) \
            firstprivate(sea_level, rho_w_g)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int i = 0; i < var.surfinfo.ntop; ++i) {
        int n = (*var.surfinfo.top_nodes)[i];
        double z = (*var.coord)[n][NDIMS-1];
        double p_water = (z < sea_level) ? rho_w_g * (sea_level - z) : 0.0;

        double c[NDIMS];
        for (int d = 0; d < NDIMS; ++d) c[d] = (*var.coord)[n][d];
        double p_ref_node = surface.pressure(param, c);

        (*stress_n)[n][NDIMS-1] = p_ref_node - p_water;
        (*stress_n)[n][(NDIMS-1)*2] = 0.0;
#ifdef THREED
        (*stress_n)[n][5] = 0.0;
#endif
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
                             const SurfaceReference &surface, const RemeshScratch &rs,
                             tensor_t *stress, double_vec *stressyy, bool averaged)
{
    // With a force-balanced remap, correct_remapped_stress() finishes the stress.
    if (!averaged && !rs.force_balanced_stress_remap)
        mark_carried(var, {FIELD(stress), FIELD(stressyy)});
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Restore total stress using the reference loads of the receiving elements.
    // The window average already contains the pore load of each sample in time.
    const double_vec *pore_excess = averaged ? nullptr : remesh_pore_excess(param, var);
    tensor_t *stress_n = averaged ? rs.avg_stress_n.get() : rs.stress_n.get();
    if (stress_n)
        spr_node_to_elem(param, var, surface, rs, stress_n, rs.stressyy_n.get(),
                         pore_excess, stress, stressyy);

    const int_vec *remesh_is_changed = rs.remesh_is_changed.get();
    const double_vec *spr_p_ref_old = rs.spr_p_ref_old.get();
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, stress, stressyy, surface, \
            remesh_is_changed, spr_p_ref_old, pore_excess)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        double p_ref;
        if ((*remesh_is_changed)[e] == 0) {
            // Keep the old reference for untouched elements.
            p_ref = (*spr_p_ref_old)[e];
        } else {
            ConstConnAccessor conn = (*var.connectivity)[e];
            double c[NDIMS] = {0.0};
            for (int k = 0; k < NODES_PER_ELEM; ++k)
                for (int d = 0; d < NDIMS; ++d)
                    c[d] += (*var.coord)[conn[k]][d];
            for (int d = 0; d < NDIMS; ++d)
                c[d] /= NODES_PER_ELEM;
            p_ref = surface.pressure(param, c);
        }
        if (pore_excess) p_ref += remesh_pore_load<false>(var, *pore_excess, e);
        TensorAccessor s = (*stress)[e];
        for (int d = 0; d < NDIMS; ++d) s[d] -= p_ref;

        if (stressyy)
            (*stressyy)[e] -= p_ref;
    }

    #pragma acc wait

}

double_vec dt_controls(const Param& param)
{
    // Checkpoint order; changing it requires a new dt-controls version.
    const Control& c = param.control;
    return {static_cast<double>(c.has_PT), c.fixed_dt, c.dt_fraction,
            static_cast<double>(c.is_quasi_static), c.inertial_scaling,
            c.characteristic_speed, static_cast<double>(c.use_global_velocity_scaling),
            static_cast<double>(c.mass_scaling_reference_speed), c.rsf_dtheta_max,
            static_cast<double>(c.has_thermal_diffusion),
            static_cast<double>(c.has_hydraulic_diffusion),
            static_cast<double>(c.has_darcy_heat_advection),
            static_cast<double>(c.has_darcy_thermal_buoyancy),
            c.has_moving_mesh ? max_surface_diffusivity(param) : 0.0};
}

double_vec dynamic_step_inputs(const Param& param)
{
    const Mat& m = param.mat;
    double_vec v = {static_cast<double>(m.mattype_ref)};
    for (int i = 0; i < m.nmat; ++i) {
        v.push_back(m.bulk_modulus[i]);
        v.push_back(m.shear_modulus[i]);
        v.push_back(m.rho0[i]);
        v.push_back(m.alpha[i]);
    }
    return v;
}

bool sediment_limits_dt(const Param& param)
{
    return param.control.fixed_dt == 0 && param.mat.rheol_type == MatProps::rh_maxwell &&
        (!param.mat.ti_stiffness.empty() || !param.mat.ti_viscosity_ratios.empty());
}


bool can_deposit(const Param& param, const Variables& var, int step)
{
    return (var.material_fractions && param.control.surface_process_option != 0) ||
        step % param.mesh.quality_check_step_interval == 0;
}


bool can_choose_dt(const Param& param, const Variables& var, int step)
{
    return chooses_dt_every_step(param) || needs_local_step_refresh(param, var) ||
        step % slow_updates_interval == 0 ||
        (sediment_limits_dt(param) && param.control.has_moving_mesh && can_deposit(param, var, step));
}


// The coupling estimate uses the full CFL ceiling even when the
// water inventory imposes a shorter step.
static double inventory_step(double dt, double single, double opening_rate, double relative_mass_rate,
                             bool resolve, double target)
{
    const double fine = std::max(single, 0.25*dt);
    // Near a new hydraulic connection, approach the predicted
    // contact by halving the remaining time. Stop at the inventory
    // tolerance on the fine interval or the single-rate step. Never
    // compound cuts on an already shortened step.
    const double floor = resolve ? std::max(single,target*fine) : fine;
    if (opening_rate*dt >= 1) {
        const double approach = resolve ? std::max(floor,0.5/opening_rate) : fine;
        dt = std::min({dt,fine,approach});
    }
    else if (relative_mass_rate*dt > target)
        dt = std::min(dt,std::max(floor,target/relative_mass_rate));
    return dt;
}

// Rectangle versus trapezoid in each direction of the split.
// Predict a quadratic local defect relative to the integral
// scale of one unrestricted mechanical interval. Even a sealed
// material can exchange stress with the fluid.
static double coupling_step(double ceiling, double previous, double ratio, double target)
{
    if (ratio*ceiling > 2*target*previous) {
        const double factor = std::sqrt((2*target/ratio)*(previous/ceiling));
        return ceiling*std::max(0.25,factor);
    }
    return ceiling;
}

#pragma acc routine seq
static inline void update_coupling_rate_maxima(const Variables &var, int e, const array_t &start,
                                               ConstArrayIndirectAccessor v, double feedback, double modulus,
                                               double &rate_change, double &rate_scale)
{
    // Compare both endpoints on the same simplex. The velocity
    // difference includes the pressure kick and imposed constraints.
    double g[NDIMS][NODES_PER_ELEM];
    get_shape_gradients(var,e,g);
    const auto old = start.view_const((*var.connectivity)[e]);
    double before = 0, after = 0;
    for (int i = 1; i < NODES_PER_ELEM; ++i)
        for (int d = 0; d < NDIMS; ++d) {
            before += (old[i][d]-old[0][d])*g[d][i];
            after += (v[i][d]-v[0][d])*g[d][i];
        }
    // The undrained increment converts the omitted volumetric
    // rate into a stress rate and vanishes for uncoupled rock.
    rate_change = std::max(rate_change,feedback*std::fabs(after-before));
    rate_scale = std::max(rate_scale,modulus*std::max(std::fabs(after),std::fabs(before)));
}

#pragma acc routine seq
static inline double darcy_heat_advection_dt(const Param &param, const Variables &var, int e, double minh)
{
    double q[NDIMS], norm = 0;
    hydraulic_element_flux(param, var, e, q);
    for (int d = 0; d < NDIMS; ++d) norm += q[d]*q[d];
    const double speed = var.mat->rho_fluid_reference()*var.mat->cp_fluid()*
        std::sqrt(norm)/var.mat->vol_heat_capacity(e);
    return speed > 0 ? 0.5*minh/speed : std::numeric_limits<double>::max();
}

// For a lumped P1 simplex with N corners and minimum height h,
// |div u|^2 <= N sum |u_i|^2 / h^2. The added squared frequency
// is bounded by N^2 B/(rho h^2) for undrained stiffening B.
// Add it to the dry CFL estimate using the central difference limit 2/omega.
static double coupled_wave_step(double dry_step, double min_bulk_to_dry_density_ratio,
                                double pressure_wave_time_squared)
{
    const double scaled_step = 0.5*NODES_PER_ELEM*dry_step;
    return dry_step / std::sqrt(1/min_bulk_to_dry_density_ratio + scaled_step*scaled_step/pressure_wave_time_squared);
}

// Upper bound for simple_diffusion(), including the two slope multipliers in 2D.
double max_surface_diffusivity(const Param& param)
{
    const Control& c = param.control;
    if (c.surface_process_option != 1 && c.surface_process_option != 102) return 0;
#ifdef THREED
    return c.surface_diffusivity;
#else
    return c.surface_diffusivity * std::max({1.0, c.surf_diff_ratio_terrig, c.surf_diff_ratio_marine});
#endif
}

#ifdef THREED
// simple_diffusion() uses horizontal projections. On a segment or triangle
// the squared shape gradients are bounded by 1/h^2 for projected altitude h.
// Their projections in any direction sum to zero. For a segment or
// triangle this bounds the largest Gram eigenvalue by 2/h^2.
#pragma acc routine seq
static double min_projected_altitude_squared(const Variables& var, int e, int facet)
{
    const auto conn = (*var.connectivity)[e];
    ConstArrayAccessor a = (*var.coord)[conn[NODE_OF_FACET[facet][0]]];
    ConstArrayAccessor b = (*var.coord)[conn[NODE_OF_FACET[facet][1]]];
    const double x = b[0] - a[0];
    ConstArrayAccessor c = (*var.coord)[conn[NODE_OF_FACET[facet][2]]];
    const double y = b[1] - a[1], u = c[0] - a[0], v = c[1] - a[1];
    const double det = x*v - y*u;
    const double longest2 = std::max(std::max(x*x+y*y, u*u+v*v), (x-u)*(x-u)+(y-v)*(y-v));
    return longest2 > 0 ? det*det / longest2 : 0;
}
#endif

#if defined(ACC) && defined(_OPENACC)
// As for the flux bound in bc.cxx, avoid NVHPC 25.7's shared-memory
// reduction. Positive squared lengths sort in unsigned bit order.
__device__ void atomic_surface_min(double* minimum, double h2)
{
    if (h2 > 0)
        atomicMin(reinterpret_cast<unsigned long long*>(minimum),
                  static_cast<unsigned long long>(__double_as_longlong(h2)));
}
#pragma acc routine seq bind(atomic_surface_min)
#endif
static inline void update_min_surface_height_squared(double* minimum, double h2)
{
    if (h2 > 0) *minimum = std::min(*minimum, h2);
}

// The pre-motion estimate uses positive lengths only. Diffusion checks
// the actual projection after motion. Wait once for both the preceding
// element reductions and the optional surface reduction.
double compute_surface_diffusion_dt(const Variables& var, double surface_diffusivity)
{
    double surface_h2 = std::numeric_limits<double>::max();
    if (surface_diffusivity > 0) {
#ifdef THREED
        const auto& top = *var.bfacets[iboundz1];
        const int count = top.size();
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector copy(surface_h2) async
        for (int i = 0; i < count; ++i) {
            const double h2 = min_projected_altitude_squared(var, top[i].first, top[i].second);
            update_min_surface_height_squared(&surface_h2, h2);
        }
#else
        // simple_diffusion() uses consecutive nodes in the stored profile,
        // which need not be mesh neighbors on an overhanging surface.
        const Variables* profile = &var;
#ifdef USEMPI
        if (var.mpi && var.mpi->in_kernel()) profile = var.mpi->diffusion_profile();
#endif
        if (profile) {
            const auto& top = *profile->surfinfo.top_nodes;
            const auto& coord = *profile->coord;
            const int count = profile->surfinfo.ntop - 1;
            const int owned = profile == &var ? mpi_node_end(var) : profile->nnode;
            const bool offload = profile == &var && des_acc_offload_enabled();
            #pragma acc parallel loop if(offload) gang vector copy(surface_h2) async
            for (int i = 0; i < count; ++i) {
                if (top[i] >= owned) continue;
                const double dx = coord[top[i+1]][0] - coord[top[i]][0];
                const double h2 = dx*dx;
                update_min_surface_height_squared(&surface_h2, h2);
            }
        }
#endif
    }
    #pragma acc wait
    // On the current projection this limits the Euler diffusion number to one.
    return surface_h2 < std::numeric_limits<double>::max()
        ? (0.5 / NODES_PER_FACET) * surface_h2 / surface_diffusivity : std::numeric_limits<double>::max();
}

// Taylor coefficients of T_p(delta+z), via T_j = 2 (delta+z) T_{j-1} - T_{j-2}.
// Ratios give the nested force correction without subtracting nearly equal forces.
// The two-step scheme retains its original, unstabilized polynomial.
static double compute_wave_stability_factor(int steps, double *weight)
{
    constexpr double stabilization = .01;
    const double delta = 1. + (steps == 2 ? 0. : stabilization/(steps*steps));
    double previous[5] = {1.}, current[5] = {delta,1.};
    for (int j=2; j<=steps; ++j) {
        for (int k=j; k>=0; --k) {
            const double next = 2*(delta*current[k] + (k ? current[k-1] : 0.))-previous[k];
            previous[k] = current[k];
            current[k] = next;
        }
    }
    const double omega = 2*current[1]/current[0];
    for (int k=1; k<steps; ++k) weight[k-1] = current[k+1]/(omega*current[k]);
    return .5*std::sqrt((1+delta)*omega);
}

// Count all eligible partitions in one traversal and one collective. Every
// rank must choose the same physical interval, even across a graded interface.
static int select_local_substep_count(const Variables &var, double cutoff, double state_limit,
                                 double third, double fourth, double factor3, double factor4)
{
    const auto &plan = var.local_step;
    const double *state_dt = state_limit > 0 ? plan.rsf_step_limit.data() : nullptr;
    const double *height = plan.element_height.data();
    const int count = mpi_element_end(var);
    int fine2 = 0, fine3 = 0, fine4 = 0;
#ifndef ACC
    #pragma omp parallel for default(none) firstprivate(height,cutoff,count,state_dt,state_limit,third,fourth) reduction(+:fine2,fine3,fine4)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) deviceptr(height,state_dt) reduction(+:fine2,fine3,fine4)
    for (int e=0; e<count; ++e) {
        fine2 += height[e] < cutoff || (state_dt && state_dt[e] < state_limit);
        fine3 += height[e] < third;
        fine4 += height[e] < fourth;
    }
    double work[] = {double(count),double(fine2),double(fine3),double(fine4)};
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) var.mpi->sum(work,4);
#endif
    if (2*work[1] >= work[0]) return 1;
    int best = 2;
    double cost = (work[0]+work[1])/2;
    for (int p=3; p<=4; ++p) {
        const double factor = p == 3 ? factor3 : factor4;
        if (!factor || p*work[p-1] >= work[0]) continue;
        const double trial = (work[0]+(p-1)*work[p-1])/factor;
        if (trial < cost) { best = p; cost = trial; }
    }
    return best;
}

// An accepted outer step ends at a common physical time. Only rates
// with an explicit local treatment may exceed their single-rate bound.
static double schedule_local_steps(const Param &param, Variables &var, double dt,
                                   double shortest, double wave, double heat,
                                   double state, double coupled)
{
    auto &plan = var.local_step;
    plan.clear_schedule();
    if (!(dt > 0 && param.control.dt_fraction > 0)) return dt;
    // Only rates with their own local integrator may cross a single-step bound.
    const bool local_friction = !param.control.has_moving_mesh && param.control.rsf_dtheta_max <= 1.;
    const bool local_heat = !var.mat->has_conductivity_shape && !param.heat_point_sources.enabled;
    const double ceiling = std::min({coupled, local_friction ? HUGE_VAL : state,
                                     local_heat ? HUGE_VAL : heat});
    double interval = std::min(2*dt, param.control.dt_fraction*ceiling);
    if (!(interval > dt)) return dt;
    const double limit = interval/param.control.dt_fraction;
    const bool waves = wave < limit;
    const bool conduction = local_heat && heat < limit;
    // An Euler aging update with fraction <= 1 stays on the same side of D_c/V.
    const bool friction = local_friction && state < limit;
    if (!(waves || conduction || friction)) return dt;

    double wave_height_cutoff = waves ? shortest*(limit/wave) : 0.;
    const double heat_height_cutoff = conduction ? shortest*std::sqrt(limit/heat) : 0.;
    double factor[5] = {}, cutoff[5] = {};
    const double fraction = param.control.dt_fraction;
    if (waves && !param.control.use_global_velocity_scaling && fraction <= 1.) {
        const double other = std::min({coupled,heat,state});
        for (int p=3; p<=param.control.local_wave_max_substeps; ++p) {
            const double gain = std::min(double(p),compute_wave_stability_factor(p,plan.wave_stage_weights)/fraction);
            if (gain*dt/fraction > other) break;
            factor[p] = gain;
            cutoff[p] = shortest*((gain*dt/fraction)/wave);
        }
    }
    const int steps = select_local_substep_count(
        var, std::max(wave_height_cutoff, heat_height_cutoff), friction ? limit : 0.,
        cutoff[3], cutoff[4], factor[3], factor[4]);
    if (steps == 1) return dt;
    if (steps > 2) {
        interval = factor[steps]*dt;
        wave_height_cutoff = cutoff[steps];
    }
    if (waves) {
        plan.wave_substeps = steps;
        compute_wave_stability_factor(steps,plan.wave_stage_weights);
        mpi_sync(var,plan.element_height,MpiEntity::Element);
    }
    plan.single_step_dt = dt;
    plan.subcycle_state = friction;
    plan.wave_height_cutoff = wave_height_cutoff;
    plan.heat_height_cutoff = heat_height_cutoff;
    if (param.debug.dt && mpi_reports(var))
        std::printf("Local steps at step %d: wave=%d heat=%d friction=%d dt=%.17g s wave_steps=%d\n",
                    var.steps,waves,conduction,friction,interval,plan.wave_substeps);
    return interval;
}

// A fine displacement reaches every cell of a fine node, then spreads
// through the nodal dilation projection. Trace both supports, including
// ghost cells, once per fixed mesh.
static void classify_wave_support(Variables &var, double cutoff)
{
    auto &plan = var.local_step;
    const double *height = plan.element_height.data();
    const int nodes = mpi_node_end(var);
    const int elements = mpi_element_end(var);
    plan.is_fine_wave_node.resize(nodes);
    int *is_fine_wave_node = plan.is_fine_wave_node.data();
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(nodes,height,cutoff,is_fine_wave_node)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) deviceptr(height,is_fine_wave_node) async
    for (int n=0; n<nodes; ++n) {
        const int *patch = var.support.patch(n);
        bool fine = false;
        for (int i=0; i<var.support.size(n); ++i) fine |= height[patch[i]] < cutoff;
        is_fine_wave_node[n] = fine;
        (*var.ntmp)[n] = fine;
    }
    mpi_sync(var,*var.ntmp,MpiEntity::Node);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(elements)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) async
    for (int e=0; e<elements; ++e)
        (*var.etmp)[e] = element_mean((*var.connectivity)[e],*var.ntmp) > 0.;
    mpi_sync(var,*var.etmp,MpiEntity::Element);

    // A single maximum also tells the heat integrator whether any opening
    // exists outside the wave patch. An opening anywhere takes precedence.
    enum { dry_patch, porous_patch, existing_opening };
    int support = dry_patch;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(nodes) reduction(max:support)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) reduction(max:support) async
    for (int n=0; n<nodes; ++n) {
        bool active = false, porous = false, opened = false;
        const int *patch = var.support.patch(n);
        for (int i=0; i<var.support.size(n); ++i) {
            const int e = patch[i];
            active |= (*var.etmp)[e] != 0.;
            porous |= hydraulic_element(*var.mat,e);
            if (var.new_porosity_at_vertex &&
                (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+var.support.local(n)[i]] > 0.)
                opened = true;
        }
        // Classify locally before the reduction. A lane must not branch
        // on a running maximum shared with other iterations.
        const int node_support = opened ? existing_opening : (active && porous ? porous_patch : dry_patch);
        support = std::max(support,node_support);
    }
    // Keep the classification on the same queue as the element marks.
    // The host and MPI need the reduced support before choosing a clock.
    #pragma acc wait
    support = mpi_any(var,support);
    plan.openings_stay_closed = support != existing_opening;
    plan.wave_support = support == dry_patch ? LocalTimeStep::WaveSupport::dry
                                             : LocalTimeStep::WaveSupport::coupled;
    plan.partition_ready = true;
}

// Frozen geometry and material support can reuse the complete projection.
// With evolving support the pressure kernel tests the current corner weights,
// so a newly filled cell needs no new topological search.
static bool wave_partition_is_reusable(const Param &param, const Variables &var)
{
    const auto &c = param.control;
    return c.has_hydraulic_diffusion && !c.has_moving_mesh && !c.fixed_dt &&
        !c.use_global_velocity_scaling && !param.mat.phase_change_option &&
        (!var.mat->has_opening_material || param.mat.rheol_type == MatProps::rh_elastic) &&
        param.bc.vbc_z1 != 8 &&
        param.mat.ti_stiffness.empty() && param.mat.ti_viscosity_ratios.empty();
}

static void prepare_wave_partition(const Param &param, Variables &var)
{
    using Support = LocalTimeStep::WaveSupport;
    auto &plan = var.local_step;
    const bool reusable = wave_partition_is_reusable(param,var);
    if (reusable && plan.wave_support != Support::unknown) {
        plan.partition_ready = true;
        return;
    }
    mpi_sync(var,plan.element_height,MpiEntity::Element);
    const bool pressure = hydraulic_explicit_coupling(param) &&
        (param.control.fluid_mass_option == 1 || param.control.has_poroelastic_pressure_feedback);
    plan.openings_stay_closed = false;
    if (pressure && reusable)
        classify_wave_support(var,plan.wave_height_cutoff);
    else
        plan.wave_support = pressure ? Support::coupled : Support::dry;
    if (plan.needs_pressure_tangent() && !var.fixed_stress_buffer)
        plan.linear_pressure_storage.resize(mpi_node_end(var));
}

// Increase only the elastic interval. Storage, transport and constitutive
// limits stay in physical time, including on a user-prescribed interval.
static double schedule_coupled_wave_steps(const Param &param, Variables &var, double single,
                                      double shortest, double wave, double density_ratio,
                                      double pressure_time_squared, double other)
{
    auto &plan = var.local_step;
    plan.clear_schedule();
    const double fixed = param.control.fixed_dt;
    const double coarse = coupled_wave_step(2*wave,density_ratio,pressure_time_squared);
    const double ceiling = param.control.dt_fraction*std::min(coarse,other);
    const double interval = fixed ? fixed : std::min(2*single,ceiling);
    if (!(interval > single && interval <= ceiling && interval <= 2*single))
        return fixed ? fixed : single;
    plan.single_step_dt = fixed ? fixed : single;
    plan.wave_substeps = 2;
    plan.wave_height_cutoff = 2*shortest;
    compute_wave_stability_factor(plan.wave_substeps,plan.wave_stage_weights);
    return interval;
}

double compute_dt(const Param& param, Variables& var, const HydraulicStep *coupled, bool schedule_local)
{
    MARK_CALL(var);
    const bool fixed_step = param.control.fixed_dt != 0 && !schedule_local;

#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(schedule_local ? MpiOp::LocalTimeStep : MpiOp::TimeStep, var, coupled ? 1.0 : 0.0)) {
        const double dt = var.mpi->result();
        // The op reports a NaN velocity or dt <= 0 below and returns a non-positive
        // dt. The error frame gathers every field to rank zero, and die() stops the workers.
        if (dt <= 0) {
            var.output->write_exact_error(var);
            die_printed(EXIT_RUNTIME_NAN, "NaN velocity or dt <= 0 on the MPI ranks");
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
    // Local time stepping pairs D with each altitude and bounds the coupled
    // wave on the lumped mass. Otherwise the single-rate estimates apply.
    const bool local_steps = param.control.has_local_time_stepping;
    const bool subcycled = local_steps && param.control.hydraulic_dt_multiplier != 1;
    const bool adaptive = hydraulic_adaptive_step(param,var);
    double opening_rate = var.opening_rate, relative_mass_rate = var.max_relative_water_mass_rate;
    const bool estimate = coupled != nullptr;
    const array_t &start = estimate ? coupled->start_velocity() : *var.vel;
    double correction = estimate ? coupled->correction_peak : 0;
    double normal = estimate ? coupled->normal_scale : 0;
    double rate_change = 0, rate_scale = 0;
    var.opening_rate = var.max_relative_water_mass_rate = 0;
    double hydro_bound = 0;
    // Scaled inertia needs the global speed to turn a squared length into time squared.
    double pressure_wave_length_squared = std::numeric_limits<double>::max();
    double pressure_wave_time_squared = std::numeric_limits<double>::max();
    double min_bulk_to_dry_density_ratio = 1;
    double hydro_wave_dt = std::numeric_limits<double>::max();
    double hydro_wave_length = std::numeric_limits<double>::max();
    double hydro_wave_floor = std::numeric_limits<double>::max();
    const bool drained_wave_limit = hydraulic_uses_drained_wave_limit(param);
    double dt_thermal_advection = std::numeric_limits<double>::max();
    double minl = std::numeric_limits<double>::max();
    const bool uses_rsf_state_step_limit =
        (param.mat.rheol_type & MatProps::rh_rsf) &&
        param.mat.state_var_model == 1 &&
        param.control.rsf_slip_rate_projection_option ==
            rsf_slip_rate_projection_total_strain_rate;
    const double rsf_step_fraction = uses_rsf_state_step_limit ?
        param.control.rsf_dtheta_max : 0.0;

    // double_vec velocity_x_element(var.nelem, 0.0);
    // double_vec velocity_y_element(var.nelem, 0.0);
    // double_vec velocity_z_element(var.nelem, 0.0); // Used only for 3D
    // double vx_element = 0.0, vy_element = 0.0, vz_element = 0.0;
    // Global max velocity for elements
    double global_max_vem = 0.0;
    double global_dt_min = std::numeric_limits<double>::max(); // based on length and S wave velocity
    // Dynamic runs: half the P-wave crossing time of the stiffest element, which caps the step.
    double dt_pwave = std::numeric_limits<double>::max();
    int nan_elem_count = 0;
    const bool wave_only = schedule_local && (param.control.has_hydraulic_diffusion ||
        param.control.fixed_dt || !param.mat.ti_stiffness.empty() || !param.mat.ti_viscosity_ratios.empty());
    const bool collect_height = schedule_local && (!wave_partition_is_reusable(param,var) ||
        var.local_step.wave_support == LocalTimeStep::WaveSupport::unknown);
    if (collect_height) var.local_step.element_height.resize(var.nelem);
    const bool local_state = schedule_local && !wave_only && rsf_step_fraction > 0.;
    if (local_state) var.local_step.rsf_step_limit.resize(mpi_ee);
    double *state_dt = local_state ? var.local_step.rsf_step_limit.data() : nullptr;
    double *height = collect_height ? var.local_step.element_height.data() : nullptr;

#ifndef ACC
    const bool uses_ti = !param.mat.ti_stiffness.empty() || !param.mat.ti_viscosity_ratios.empty();
    #pragma omp parallel for reduction(min:minl, dt_maxwell, dt_rsf, dt_diffusion, dt_thermal_advection, global_dt_min, dt_pwave) \
        reduction(min:pressure_wave_length_squared, pressure_wave_time_squared, min_bulk_to_dry_density_ratio) \
        reduction(min:hydro_wave_dt, hydro_wave_length, hydro_wave_floor) \
        reduction(max: global_max_vem, hydro_bound, rate_change, rate_scale) reduction(+: nan_elem_count) \
        default(none) shared(param, var, start) firstprivate(height,state_dt,estimate,rsf_step_fraction,drained_wave_limit,subcycled,local_steps,fixed_step,mpi_eb,mpi_ee,mpi_nb,mpi_ne,uses_ti)
    // No private() clause needed: vx/vy/vz_element are declared inside the loop.
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:minl, dt_maxwell, dt_rsf, dt_diffusion, dt_thermal_advection, global_dt_min, dt_pwave) \
        reduction(min:pressure_wave_length_squared, pressure_wave_time_squared, min_bulk_to_dry_density_ratio) \
        reduction(min:hydro_wave_dt, hydro_wave_length, hydro_wave_floor) \
        reduction(max: global_max_vem, hydro_bound, rate_change, rate_scale) reduction(+: nan_elem_count) async copyin(start) deviceptr(height,state_dt) firstprivate(estimate,drained_wave_limit,subcycled,local_steps,fixed_step,mpi_eb,mpi_ee,mpi_nb,mpi_ne)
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

        // A fixed step needs only the velocity scale: for the output, and the mass of GVS.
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
        double bulk, shear;
        var.mat->elastic_moduli(e,bulk,shear);
#ifndef ACC
        const double ti_modulus = uses_ti ? var.mat->ti_stiffness_bound(e) : 0;
        if (uses_ti) {
            if (param.mat.rheol_type == MatProps::rh_maxwell) {
                // The largest relaxation rate is bounded by ||C|| / (2 eta_min).
                dt_maxwell = std::min(dt_maxwell,
                                      var.mat->ti_min_viscosity_ratio(e) * var.mat->visc_min / ti_modulus);
            }
        } else
#endif
            dt_maxwell = std::min(dt_maxwell,
                                  0.5 * var.mat->visc_min / (1e-40 + shear));
        if (rsf_step_fraction > 0) {
            const double rate =
                2.0 * minh * current_strain_rate_invariant(var, e);
            const double dc = var.mat->d_c(e);
            double limit = std::numeric_limits<double>::max();
            if (rate > 0 && dc > 0) limit = rsf_step_fraction * dc / rate;
            const double theta = (*var.state_variable)[e];
            if (theta > 0) limit = std::min(limit,rsf_step_fraction*theta);
            dt_rsf = std::min(dt_rsf,limit);
            if (state_dt) state_dt[e] = limit;
        }
        if (param.control.has_thermal_diffusion)
            dt_diffusion = std::min(dt_diffusion,
                0.5 * minh * minh / (var.mat->therm_diff_max * var.mat->conductivity_shape_at(e).bound));
        
        const bool hydraulic = param.control.has_hydraulic_diffusion && hydraulic_element(*var.mat, e);
        const double inverse_biot = hydraulic ? hydraulic_inverse_biot_modulus(*var.mat, e, var.mat->phi0(e)) : 0;
        if (hydraulic) {
            // With subcycling, pair D with its own altitude before the global
            // reduction. The transport solver enforces the assembled limit.
            double storage = hydraulic_storage(param, *var.mat, e, inverse_biot);
            if (subcycled) storage *= minh * minh;
            hydro_bound = std::max(hydro_bound,
                var.mat->permeability_shape_at(e).bound * hydraulic_mobility(*var.mat, e) / storage);
        }
        if (height) height[e] = minh;
        minl = std::min(minl, minh);
        const double dry_density = var.mat->rho(e);
        const double inertial_modulus = mass_scaling_modulus(param, bulk, shear);
        if (!param.control.is_quasi_static)
            dt_pwave = std::min(dt_pwave, 0.5*minh/std::sqrt((bulk + 4.0/3.0*shear)/dry_density));

        if (hydraulic && param.control.has_darcy_heat_advection)
            dt_thermal_advection = std::min(dt_thermal_advection, darcy_heat_advection_dt(param, var, e, minh));

        if (hydraulic && hydraulic_explicit_coupling(param)) {
            double modulus = bulk + 4.0/3.0*shear;
#ifndef ACC
            if (uses_ti) modulus = ti_modulus;
#endif
            const double feedback = drained_wave_limit ? 0 : hydraulic_wave_increment(var,e,inverse_biot);
            modulus += feedback;
            if (estimate)
                update_coupling_rate_maxima(var, e, start, v, feedback, modulus, rate_change, rate_scale);
            if (!local_steps) {
                // Use the same CFL safety factor (1/5) as global_dt_min below.
                if (!param.control.is_quasi_static) {
                    // Pores at residual saturation give the lowest density, and the
                    // saturated undrained modulus bounds a partly saturated one, so
                    // this speed bounds that of every saturation.
                    const double sat = var.mat->has_partial_saturation
                        ? element_residual_saturation(*var.mat, e) : 1;
                    const double speed = std::sqrt(modulus / hydraulic_bulk_density(*var.mat, e, sat));
                    hydro_wave_dt = std::min(hydro_wave_dt, minh / (5*speed));
                } else {
                    // rho_fict = K/(S*v)^2. Divide this length by S*v after
                    // reducing the global velocity, using the same GVS mass floor.
                    hydro_wave_length = std::min(hydro_wave_length, minh*std::sqrt(bulk/modulus)/5);
                    if (param.control.use_global_velocity_scaling) {
                        const double density_floor = dry_density*bulk / inertial_modulus;
                        hydro_wave_floor = std::min(hydro_wave_floor, minh*std::sqrt(density_floor/modulus)/5);
                    }
                }
            // Bound the pressure stiffness on the same lumped mass
            // as momentum. For GVS the mass is the larger of two floors.
            } else if (param.control.is_quasi_static) {
                if (feedback > 0) {
                    const double length_squared = minh*minh*(bulk/feedback);
                    pressure_wave_length_squared = std::min(pressure_wave_length_squared, length_squared);
                    if (param.control.use_global_velocity_scaling)
                        pressure_wave_time_squared = std::min(pressure_wave_time_squared,
                            length_squared*(dry_density/inertial_modulus));
                }
            } else {
                const double sat = var.mat->has_partial_saturation
                    ? element_residual_saturation(*var.mat, e) : 1;
                const double rho = hydraulic_bulk_density(*var.mat, e, sat);
                min_bulk_to_dry_density_ratio = std::min(min_bulk_to_dry_density_ratio, rho/dry_density);
                if (feedback > 0)
                    pressure_wave_time_squared = std::min(pressure_wave_time_squared, minh*minh*(rho/feedback));
            }
        }

        // Find global min delta t to meet CFL condition
#ifndef ACC
        if (uses_ti) {
            const double pseudo_speed = std::max(var.max_vbc_val, param.control.characteristic_speed)
                * param.control.inertial_scaling;
            const double speed = param.control.is_quasi_static
                ? pseudo_speed * std::sqrt(ti_modulus / bulk)
                : std::sqrt(ti_modulus / dry_density);
            const double directional_dt = minh / speed / 5.0;
            if (height) height[e] = directional_dt;
            global_dt_min = std::min(global_dt_min, directional_dt);
        } else
#endif
            global_dt_min = std::min(
                global_dt_min,
                minh / std::sqrt(inertial_modulus / dry_density) / 5.0);
    }

    // Fold the local surface limit into the existing MPI minimum.
    const double surface_diffusivity = fixed_step || !param.control.has_moving_mesh
        ? 0 : max_surface_diffusivity(param);
    double dt_surface = compute_surface_diffusion_dt(var, surface_diffusivity);

#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        if (!fixed_step) {
            double limits[] = {minl, dt_maxwell, dt_rsf, dt_diffusion, global_dt_min,
                               pressure_wave_length_squared, pressure_wave_time_squared,
                               min_bulk_to_dry_density_ratio, dt_thermal_advection, dt_pwave,
                               hydro_wave_dt, hydro_wave_length, hydro_wave_floor, dt_surface};
            var.mpi->minimum(limits, std::size(limits) - (surface_diffusivity == 0));
            minl=limits[0]; dt_maxwell=limits[1]; dt_rsf=limits[2]; dt_diffusion=limits[3];
            global_dt_min=limits[4]; pressure_wave_length_squared=limits[5];
            pressure_wave_time_squared=limits[6]; min_bulk_to_dry_density_ratio=limits[7]; dt_thermal_advection=limits[8];
            hydro_wave_dt=limits[10]; hydro_wave_length=limits[11]; hydro_wave_floor=limits[12];
            dt_pwave=limits[9];
            dt_surface = limits[13];
        }
        double maxima[] = {global_max_vem, hydro_bound, opening_rate, relative_mass_rate,
                           correction, normal, rate_change, rate_scale};
        var.mpi->maximum(maxima, fixed_step ? 1 : estimate ? 8 : adaptive ? 4 : 2);
        correction=maxima[4]; normal=maxima[5]; rate_change=maxima[6]; rate_scale=maxima[7];
        global_max_vem=maxima[0]; hydro_bound=maxima[1];
        opening_rate=maxima[2]; relative_mass_rate=maxima[3];
        nan_elem_count=var.mpi->sum(nan_elem_count);
    }
#endif

    // check_nan() is the broad detector, but the regular frame path Output::write() never
    // calls it (only write_exact() does), so this narrow check closes that gap. Not a
    // universal net: compute_dt runs every slow_updates_interval steps, so a NaN that
    // reaches the markers first exits EXIT_RUNTIME_LOOKUP instead.
    if (nan_elem_count > 0) {
        std::ostringstream msg;
        msg << "NaN velocity in " << nan_elem_count << " elements at step " << var.steps
            << " -- stopping before writing further frames.";
        if (mpi_reports(var)) std::cerr << "Error: " << msg.str() << '\n';
        if (in_op) return 0;
        // write_exact_error() runs check_nan(), which dies on any NaN it finds in vel;
        // the stop below still covers an element mean gone NaN from Inf - Inf.
        if (var.output) var.output->write_exact_error(var);
        die_printed(EXIT_RUNTIME_NAN, msg.str());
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

    double dt_advection = 0;
    double dt_elastic = 0;

    if(param.control.use_global_velocity_scaling)
    {
        dt_advection = 0.5 * minl / global_max_vem;
        dt_elastic = (param.control.is_quasi_static) ?
        0.5 * minl / (global_max_vem * param.control.inertial_scaling) :
        0.5 * minl / std::sqrt(param.mat.bulk_modulus[param.mat.mattype_ref] / param.mat.rho0[param.mat.mattype_ref]);
        dt_elastic = std::max(dt_elastic, global_dt_min);
    }
    else
    {
        dt_advection = 0.5 * minl / max_vbc_val;
        dt_elastic = (param.control.is_quasi_static) ?
        0.5 * minl / (max_vbc_val * param.control.inertial_scaling) :
        0.5 * minl / std::sqrt(param.mat.bulk_modulus[param.mat.mattype_ref] / param.mat.rho0[param.mat.mattype_ref]);
    }
    // The reference material's estimate can exceed the crossing time of a stiffer element, and
    // the floor above can raise it further; the P-wave limit has the last word.
    if (!param.control.is_quasi_static)
        dt_elastic = std::min(dt_elastic, dt_pwave);

#ifndef ACC
    if (uses_ti) {
        dt_elastic = std::min(dt_elastic, global_dt_min);
        if (height) {
            // Classify a fast direction by its own travel time.
            const double length_per_time = minl/dt_elastic;
            #pragma omp parallel for default(none) firstprivate(height,mpi_ee,length_per_time)
            for (int e=0; e<mpi_ee; ++e) height[e] *= length_per_time;
        }
    }
#endif
    double dt_hydro_wave = hydro_wave_dt;
    if (!local_steps && hydraulic_explicit_coupling(param) && param.control.is_quasi_static) {
        const double scale = param.control.inertial_scaling *
            (param.control.use_global_velocity_scaling ? global_max_vem : max_vbc_val);
        dt_hydro_wave = hydro_wave_length/scale;
        // max(min(a),min(b)) <= min(max(a,b)): conservative also for mixed
        // materials whose velocity ceiling is reached in different elements.
        if (param.control.use_global_velocity_scaling)
            dt_hydro_wave = std::max(dt_hydro_wave, hydro_wave_floor);
    }
    const bool has_pressure_stiffness = param.control.is_quasi_static ?
        pressure_wave_length_squared < std::numeric_limits<double>::max() :
        pressure_wave_time_squared < std::numeric_limits<double>::max();
    if (local_steps && (has_pressure_stiffness || min_bulk_to_dry_density_ratio < 1)) {
        if (param.control.is_quasi_static) {
            // Scaled mass is K/v^2. GVS also supplies a lower bound on mass.
            // The larger global minimum bounds the minimum of the local maxima from below.
            const double speed = param.control.inertial_scaling *
                (param.control.use_global_velocity_scaling ? global_max_vem : max_vbc_val);
            const double scaled_time_squared = pressure_wave_length_squared/(speed*speed);
            pressure_wave_time_squared = param.control.use_global_velocity_scaling ?
                std::max(scaled_time_squared, pressure_wave_time_squared) : scaled_time_squared;
        }
        dt_hydro_wave = coupled_wave_step(dt_elastic, min_bulk_to_dry_density_ratio, pressure_wave_time_squared);
    }

    // The step is the smallest of the limits, times dt_fraction.
    // The single-rate estimate uses max D and the minimum mesh altitude.
    double dt_hydro_global = std::numeric_limits<double>::max();
    // At zero the pressure solver alone enforces the diffusion limit.
    // Keep the elementwise bound for the coupling predictor below.
    if (hydro_bound > 0 && param.control.hydraulic_dt_multiplier != 0)
        dt_hydro_global = subcycled ? 0.5 * param.control.hydraulic_dt_multiplier / hydro_bound
                                    : 0.5 * minl * minl / hydro_bound * param.control.hydraulic_dt_multiplier;
    double dt = std::min({dt_elastic, dt_maxwell, dt_rsf, dt_advection,
                          dt_diffusion, dt_hydro_global, dt_hydro_wave, dt_thermal_advection, dt_surface}) *
                param.control.dt_fraction;
    if (wave_only)
        dt = schedule_coupled_wave_steps(param,var,dt,minl,dt_elastic,min_bulk_to_dry_density_ratio,
                                    pressure_wave_time_squared,std::min({dt_maxwell,dt_rsf,dt_advection,
                                    dt_diffusion,dt_hydro_global,dt_thermal_advection,dt_surface}));
    const double stress_ratio = estimate && normal > 0 ? correction/normal : 0;
    const double volume_ratio = estimate && rate_scale > 0 ? rate_change/rate_scale : 0;
    const auto limit_coupled_interval = [&](double ceiling) {
        constexpr double target = 0.05;
        double accepted = ceiling;
        if (adaptive && hydro_bound > 0) {
            const double single = 0.5 * param.control.dt_fraction / hydro_bound;
            accepted = inventory_step(ceiling,single,opening_rate,relative_mass_rate,
                                      estimate && var.new_porosity_at_vertex,target);
        }
        if (estimate)
            accepted = std::min(accepted,coupling_step(ceiling,var.dt,std::max(stress_ratio,volume_ratio),target));
        return accepted;
    };
    double ceiling = dt;
    dt = limit_coupled_interval(ceiling);
    if (wave_only && var.local_step.has_waves() && dt < ceiling) {
        // The cutback has its own scale. Re-evaluate it on the ordinary
        // ceiling so a rejected extension cannot lengthen the next step.
        ceiling = var.local_step.single_step_dt;
        var.local_step.clear_schedule();
        dt = limit_coupled_interval(ceiling);
    }
    if (param.debug.dt && mpi_reports(var)) {
        std::cout << "step #" << var.steps << "  dt: " << dt_maxwell << " "
                  << dt_rsf << " " << dt_diffusion << " "
                  << dt_hydro_global << " " << dt_advection << " " << dt_elastic
                  << " sec, hydraulic wave limit = " << dt_hydro_wave
                  << " sec, surface diffusion limit = " << dt_surface << " sec\n";
        if (estimate)
            std::printf("  Coupled step %d: h=%.17g ceiling=%.17g stress=%.17g volume=%.17g next=%.17g\n",
                        var.steps,var.dt,ceiling,stress_ratio,volume_ratio,dt);
        if (param.control.hydraulic_dt_multiplier == 0)
            std::cout << "  Automatic mechanics step = " << dt
                      << " sec, diffusion intervals = " << 2*hydro_bound*dt << "\n";
    }
    if (dt <= 0) {
        std::ostringstream msg;
        msg << "dt <= 0!  " << dt_maxwell << " " << dt_rsf << " " << dt_diffusion
            << " " << dt_hydro_global << " " << dt_advection << " " << dt_elastic
            << ", hydraulic wave limit = " << dt_hydro_wave
            << " sec, surface diffusion limit = " << dt_surface << " sec";
        if (mpi_reports(var)) std::cerr << "Error: " << msg.str() << '\n';
        if (in_op) return dt;
        if (var.output) var.output->write_exact_error(var);
        die_printed(EXIT_RUNTIME_NAN, msg.str());
    }
    
    if (wave_only && var.local_step.has_waves())
        prepare_wave_partition(param,var);
    if (schedule_local && !wave_only)
        return schedule_local_steps(param,var,dt,minl,dt_elastic,dt_diffusion,dt_rsf,
                                    std::min({dt_maxwell,dt_advection,dt_hydro_global,
                                              dt_hydro_wave,dt_thermal_advection,dt_surface}));
    return dt;
}

constexpr int pressure_storage_index = 4, invalid_storage_index = 5;

#pragma acc routine seq
static inline void assemble_hydraulic_storage(const Param &param, const Variables &var,
                                             int e, ElemCacheAccessor tr)
{
    if (hydraulic_element(*var.mat, e)) {
        const double storage = hydraulic_storage(param, *var.mat, e);
        const double diffusivity = hydraulic_mobility(*var.mat, e) / storage;
        tr[pressure_storage_index] = storage * (*var.volume)[e] / NODES_PER_ELEM;
        tr[invalid_storage_index] = !(storage > 0 && std::isfinite(storage)) ||
                                  !std::isfinite(diffusivity) || diffusivity < 0 ||
                                  (var.pore_strain && !biot_porosity_valid(*var.mat,e,var.mat->phi(e))) ||
                                  (var.structural_porosity && !((*var.structural_porosity)[e] >= 0 &&
                                                            (*var.structural_porosity)[e] < 1));
    } else {
        tr[pressure_storage_index] = 0;
        tr[invalid_storage_index] = 0;
    }
}

void compute_mass(const Param &param, const Variables &var,
                  double max_vbc_val, double_vec &volume_n,
                  double_vec &mass, double_vec &tmass, double_vec &nodal_pressure_storage, double_vec &ymass,
                  elem_cache &tmp_result, bool rebuild_hydraulics)

{
    MARK_CALL_BUT(rebuild_hydraulics ? -1 : FIELD(nodal_pressure_storage), var);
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
    if (hydraulic) var.hydro_step_limit = 0;
    var.thermal_step_limit = 0;

#ifndef ACC
#ifdef GPP1X
    #pragma omp parallel default(none) shared(var, param, volume_n, mass, tmass, nodal_pressure_storage, ymass, \
        pseudo_speed, pseudo_speed_ATP, tmp_result) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,hydraulic)
#else
    #pragma omp parallel default(none) shared(var, param, volume_n, mass, tmass, nodal_pressure_storage, ymass, \
        tmp_result) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,hydraulic)
#endif
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,hydraulic)
        for (int e=mpi_eb; e<mpi_ee;e++) {
            ElemCacheAccessor tr = tmp_result[e];
            double bulk, shear;
            var.mat->elastic_moduli(e,bulk,shear);
            double rho;

            if (param.control.is_quasi_static) {
                const double speed = param.control.use_global_velocity_scaling
                    ? std::min(pseudo_speed_ATP,
                               std::sqrt(mass_scaling_modulus(param, bulk, shear) / var.mat->rho(e)))
                    : pseudo_speed;
                rho = bulk / (speed * speed);
            } else if (param.control.has_hydraulic_diffusion) {
                // The density gravity loads: pores filled to the element saturation.
                rho = var.mat->has_partial_saturation ? partial_bulk_density(var, e)
                                                      : hydraulic_bulk_density(*var.mat, e);
            } else {
                rho = var.mat->rho(e);
            }

            double m = rho * (*var.volume)[e] / NODES_PER_ELEM;
            const double tm = has_temperature_transport(param)
                ? var.mat->vol_heat_capacity(e) * (*var.volume)[e] / NODES_PER_ELEM : 0.0;
            if (hydraulic) assemble_hydraulic_storage(param, var, e, tr);
            const double ym = 9 * bulk * shear / (3 * bulk + shear) / NODES_PER_ELEM; // Young's modulus

            tr[0] = (*var.volume)[e];
            tr[1] = m;
            tr[2] = tm;
            tr[3] = ym;
        }

#if !defined(ACC) && defined(USEMPI)
        #pragma omp master
#endif
        {
            mpi_begin_gather(var,tmp_result,hydraulic ? invalid_storage_index : pressure_storage_index);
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
                if (hydraulic) nodal_pressure_storage[n]=0;
                ymass[n]=0;
        
                const int npatch = var.support.size(n);
                const int* patch = var.support.patch(n);
                for (int i=0; i<npatch; ++i) {
                    ConstElemCacheAccessor tr = tmp_result[patch[i]];
                    volume_n[n] += tr[0];
                    mass[n] += tr[1];
                    if (has_temperature_transport(param))
                        tmass[n] += tr[2];
                    if (hydraulic) nodal_pressure_storage[n] += tr[pressure_storage_index];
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
            invalid_hydraulics |= tmp_result[e][invalid_storage_index] != 0;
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
    double length = std::max(param.mesh.xlength, param.mesh.zlength);
#ifdef THREED
    length = std::max(length, param.mesh.ylength);
#endif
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
        double bulk, shear;
        var.mat->elastic_moduli(e,bulk,shear);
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


static bool match_simplex_vertices(ConstArrayIndirectAccessor old, ConstArrayIndirectAccessor current,
                                   int *current_to_old, double tolerance)
{
    bool matched[NODES_PER_ELEM] = {};
    int permutation[NODES_PER_ELEM];
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        int match = -1;
        for (int j = 0; j < NODES_PER_ELEM && match < 0; ++j) {
            if (matched[j]) continue;
            bool coincident = true;
            for (int d = 0; d < NDIMS; ++d)
                coincident = coincident && std::fabs(old[j][d]-current[i][d]) <= tolerance;
            if (coincident) match = j;
        }
        if (match < 0) return false;
        matched[match] = true;
        permutation[i] = match;
    }
    if (current_to_old) std::copy_n(permutation,NODES_PER_ELEM,current_to_old);
    return true;
}
namespace { namespace overlap {

#if defined(THREED) && defined(OVERLAP_REAL)
using Real = OVERLAP_REAL;
#elif defined(THREED)
using Real = long double;
#else
using Real = double;
#endif

constexpr int N = NDIMS + 1;
#ifdef THREED
constexpr int MAX_VERTEX = 32;
#endif
// The new simplex's faces and the half-spaces of clipped_simplex_volume().
constexpr int MAX_PLANE = N + MAX_OVERLAP_HALF_SPACES;
using Point = std::array<Real, NDIMS>;
using Simplex = std::array<Point, N>;
// The affine function c[0] + c[1..NDIMS]·x, not negative on the kept side.
using Plane = std::array<Real, N>;

struct Bounds {
    double lower[NDIMS];
    double upper[NDIMS];
};

static Bounds simplex_bounds(ConstArrayIndirectAccessor coordinate)
{
    Bounds bounds;
    for (int d = 0; d < NDIMS; ++d) {
        bounds.lower[d] = bounds.upper[d] = coordinate[0][d];
        for (int j = 1; j < N; ++j) {
            const double x = coordinate[j][d];
            bounds.lower[d] = std::min(bounds.lower[d], x);
            bounds.upper[d] = std::max(bounds.upper[d], x);
        }
    }
    return bounds;
}

// Bound on the overlap of two cells that only touch, from their boxes, which must overlap. A face whose
// vertices are off by shift along each axis sweeps at most the section of the common box across that axis.
static double touching_volume(const Bounds &a, const Bounds &b, double shift)
{
    double width[NDIMS];
    for (int d = 0; d < NDIMS; ++d)
        width[d] = std::min(a.upper[d], b.upper[d]) - std::max(a.lower[d], b.lower[d]) + shift;
    double sum = 0;
    for (int d = 0; d < NDIMS; ++d) {
        double strip = shift;
        for (int k = 0; k < NDIMS; ++k)
            if (k != d) strip *= width[k];
        sum += strip;
    }
    return sum;
}

static bool disjoint(const Bounds &a, const Bounds &b)
{
    for (int d = 0; d < NDIMS; ++d)
        if (a.upper[d] <= b.lower[d] || b.upper[d] <= a.lower[d])
            return true;
    return false;
}

#ifdef THREED
static Real dot(const Point &a, const Point &b)
{
    Real value = 0;
    for (int d = 0; d < NDIMS; ++d) value += a[d]*b[d];
    return value;
}
#endif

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

static Real evaluate(const Plane &plane, const Point &x)
{
    Real value = plane[0];
    for (int d = 0; d < NDIMS; ++d) value += plane[d+1]*x[d];
    return value;
}

struct Shape {
    Plane coefficient[N] = {};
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
        return evaluate(coefficient[j],x);
    }
};

static Simplex relative_vertices(ConstArrayIndirectAccessor cell, ConstArrayAccessor origin, Real scale)
{
    Simplex points;
    for (int j=0; j<N; ++j)
        for (int d=0; d<NDIMS; ++d) points[j][d] = (Real(cell[j][d])-origin[d])/scale;
    return points;
}

#ifdef THREED
constexpr Real face_roundoff = 128*std::numeric_limits<double>::epsilon();

// A target face separates the tetrahedra if all donor vertices lie
// outside or coincide with corners of that face. Leave other near
// contacts to the full clipper in the donor frame.
static bool separated(const Shape &shape, const Simplex &target, ConstArrayAccessor origin,
                      ConstArrayIndirectAccessor source, double reach)
{
    const Simplex points = relative_vertices(source,origin,1);
    for (int face=0; face<N; ++face) {
        // Twice the sum of the enclosing radii bounds the spread on every axis.
        Real scale = 1.;
        for (int d=0; d<NDIMS; ++d) scale += 2*reach*std::fabs(shape.coefficient[face][d+1]);
        const Real tol = face_roundoff*scale;
        bool outside = false;
        int j = 0;
        for (; j<N; ++j) {
            const Real value = shape.at(face,points[j]);
            if (value < -tol) {
                outside = true;
            } else {
                if (value > tol) break;
                const auto corner = std::find(target.begin(),target.end(),points[j]);
                if (corner == target.end() || corner == target.begin()+face) break;
            }
        }
        if (outside && j == N) return true;
    }
    return false;
}
#endif

// A half-space in the frame x' = (x - origin)/scale, with a unit normal.
static Plane scaled_plane(const HalfSpace &half_space, ConstArrayIndirectAccessor origin, Real scale)
{
    Plane plane;
    Real value = half_space.offset;
    for (int d = 0; d < NDIMS; ++d) {
        value += half_space.normal[d]*(Real(origin[0][d])-half_space.origin[d]);
        plane[d+1] = half_space.normal[d];
    }
    plane[0] = value/scale;
    return plane;
}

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

struct ShapeValues {
    Real donor[N], target[N];

    void evaluate_at(const Point &point, const Shape &old, const Shape &current)
    {
        for (int i = 0; i < N; ++i) {
            donor[i] = old.at(i,point);
            target[i] = current.at(i,point);
        }
    }
};

static void integrate_moments(Real v, const ShapeValues *const values[N],
                              bool integrate_shape_products, bool integrate_first_moments,
                              SimplexOverlap &result)
{
    Real suma[N]={}, sumb[N]={};
    for (int k = 0; k < N; ++k)
        for (int j = 0; j < N; ++j) {
            suma[j] += values[k]->donor[j];
            sumb[j] += values[k]->target[j];
        }
    if (integrate_first_moments)
        for (int i = 0; i < N; ++i) {
            result.donor_moment[i] += v*suma[i]/N;
            result.target_moment[i] += v*sumb[i]/N;
        }
    if (!integrate_shape_products) return;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j) {
            Real value = suma[j]*sumb[i];
            for (int k = 0; k < N; ++k) value += values[k]->donor[j]*values[k]->target[i];
            result.product[i][j] += v*value/(N*(N+1));
        }
}

#ifdef THREED
// The old simplex clipped by the planes, face by face: the faces of the current
// simplex and any half-spaces. Use the same signed value for classifying
// vertices and intersecting edges, so the clipped faces and their cap
// share the same boundary.
static SimplexOverlap clip(const Simplex &old, const Shape &old_shape,
                           const Shape &current_shape, const Plane *planes, const Real *tolerance,
                           int plane_count, Real scale_volume, bool integrate_shape_products,
                           bool integrate_first_moments)
{
    // Every later cut stays inside the donor. Skip a target plane that
    // contains all its vertices, leaving near contacts to the tolerant clip.
    bool covered[N];
    for (int p = 0; p < N; ++p) {
        bool outside = false, inside = false;
        covered[p] = true;
        for (const Point &point : old) {
            const Real value = evaluate(planes[p],point);
            inside |= value > tolerance[p];
            outside |= value < -tolerance[p];
            covered[p] &= value >= 0;
            if (inside && !covered[p]) break;
        }
        if (outside && !inside) return {};
    }
    struct Face { int count; Point vertex[MAX_VERTEX]; };
    struct Polyhedron { int count; Face face[N+MAX_PLANE]; };
    Polyhedron buffers[2];
    Polyhedron *poly = &buffers[0], *next = &buffers[1];
    const int corners[N][NDIMS] = {{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    poly->count = N;
    for (int f = 0; f < N; ++f) {
        poly->face[f].count = NDIMS;
        for (int j = 0; j < NDIMS; ++j) poly->face[f].vertex[j] = old[corners[f][j]];
    }
    Face cap;
    auto append = [](Face &face, const Point &point) {
        if (face.count == MAX_VERTEX)
            die(EXIT_INTERNAL_ASSERT,"Simplex clip exceeds its face vertex bound.");
        face.vertex[face.count++] = point;
    };
    auto add_to_cap = [&](const Point &point) {
        auto end = cap.vertex+cap.count;
        if (std::find(cap.vertex,end,point) == end) append(cap,point);
    };
    for (int plane = 0; plane < plane_count; ++plane) {
        if (plane < N && covered[plane]) continue;
        next->count = 0;
        cap.count = 0;
        bool inside = false, outside = false;
        for (int f = 0; f < poly->count; ++f) {
            const Face &face = poly->face[f];
            Real value[MAX_VERTEX];
            for (int j = 0; j < face.count; ++j) {
                const Real distance = evaluate(planes[plane],face.vertex[j]);
                // Keep the outer simplex tolerance. Internal partition
                // planes have a complementary side. Moving both sides
                // outward can duplicate a nearly coincident cap after
                // successive cuts. Classify shared vertices on the plane.
                value[j] = plane < N ? distance+tolerance[plane] :
                    (std::fabs(distance) <= tolerance[plane] ? 0 : distance);
                inside |= distance > tolerance[plane];
                outside |= value[j] < 0;
            }
            // Each original face contributes at most one clipped face.
            Face &clipped = next->face[next->count];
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
            if (clipped.count >= NDIMS) ++next->count;
        }
        if (!outside) continue;
        if (!inside) return {};
        if (cap.count >= NDIMS) {
            Point center{}, normal, u{}, v;
            for (int k = 0; k < cap.count; ++k)
                for (int d = 0; d < NDIMS; ++d) center[d] += cap.vertex[k][d]/cap.count;
            for (int d = 0; d < NDIMS; ++d) normal[d] = planes[plane][d+1];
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
                ordered[k] = {portable::atan2(dot(v,delta),dot(u,delta)), point};
            }
            std::sort(ordered,ordered+cap.count,
                      [](const auto &a, const auto &b) { return a.first < b.first; });
            for (int k = 0; k < cap.count; ++k) cap.vertex[k] = ordered[k].second;
            if (next->count == N+MAX_PLANE)
                die(EXIT_INTERNAL_ASSERT,"Simplex clip exceeds its face bound.");
            Face &face = next->face[next->count++];
            face.count = cap.count;
            std::copy_n(cap.vertex, cap.count, face.vertex);
        }
        std::swap(poly, next);
        if (!poly->count) return {};
    }
    Point center{};
    int count = 0;
    for (int f = 0; f < poly->count; ++f)
        for (int j = 0; j < poly->face[f].count; ++j) {
            ++count;
            for (int d = 0; d < NDIMS; ++d) center[d] += poly->face[f].vertex[j][d];
        }
    if (!count) return {};
    for (int d = 0; d < NDIMS; ++d) center[d] /= count;
    SimplexOverlap result;
    // All tetrahedra in a face fan share the two centers and each edge endpoint twice.
    const bool need_values = integrate_shape_products || integrate_first_moments;
    ShapeValues at_center, at_midpoint, at_vertex[MAX_VERTEX];
    if (need_values) at_center.evaluate_at(center,old_shape,current_shape);
    for (int f = 0; f < poly->count; ++f) {
        const Face &face = poly->face[f];
        Point midpoint{};
        for (int j = 0; j < face.count; ++j)
            for (int d = 0; d < NDIMS; ++d) midpoint[d] += face.vertex[j][d]/face.count;
        if (need_values) {
            at_midpoint.evaluate_at(midpoint,old_shape,current_shape);
            for (int j = 0; j < face.count; ++j)
                at_vertex[j].evaluate_at(face.vertex[j],old_shape,current_shape);
        }
        for (int j = 0; j < face.count; ++j) {
            const int next = (j+1)%face.count;
            const Real v = volume({center,midpoint,face.vertex[j],face.vertex[next]})*scale_volume;
            result.volume += v;
            if (v == 0 || !need_values) continue;
            const ShapeValues *values[N] = {&at_center,&at_midpoint,&at_vertex[j],&at_vertex[next]};
            integrate_moments(v,values,integrate_shape_products,integrate_first_moments,result);
        }
    }
    return result;
}

// Map the physical cuts to the donor reference tetrahedron. The
// receiver uses the same basis functions in its own vertex order.
static SimplexOverlap clip_matching_cell(const Simplex &old, const int *donor_index,
        Plane *planes, const Real *tolerance, int plane_count, double cell_volume,
        bool integrate_shape_products, bool integrate_first_moments)
{
    Simplex unit{};
    for (int d = 0; d < NDIMS; ++d) unit[d+1][d] = 1;
    Shape basis, receiver;
    basis.build(unit);
    for (int p = 0; p < N; ++p)
        planes[p] = receiver.coefficient[p] = basis.coefficient[donor_index[p]];
    for (int p = N; p < plane_count; ++p) {
        const Plane physical = planes[p];
        for (int d = 0; d < NDIMS; ++d)
            planes[p][d+1] = std::inner_product(old[d+1].begin(),old[d+1].end(),
                                                physical.begin()+1,Real{0});
    }
    return clip(unit,basis,receiver,planes,tolerance,plane_count,6*cell_volume,
                integrate_shape_products,integrate_first_moments);
}
#endif

// The overlap of the source simplex with the target simplex and the half-spaces, in the
// frame of the source simplex. Empty if one of the simplices is degenerate.
static std::optional<SimplexOverlap> intersect(ConstArrayIndirectAccessor source, ConstArrayIndirectAccessor target,
                                               const Bounds &source_bounds, const Bounds &target_bounds,
                                               const HalfSpace *half_spaces, int half_space_count,
                                               bool integrate_shape_products, bool integrate_first_moments,
                                               [[maybe_unused]] bool pad_faces = true)
{
    SimplexOverlap result;
    Real scale = 0;
#ifdef THREED
    Real span[NDIMS];
#endif
    for (int d = 0; d < NDIMS; ++d) {
        const Real source_extent = Real(source_bounds.upper[d]) - source_bounds.lower[d];
        scale = std::max(scale, source_extent);
#ifdef THREED
        const Real target_extent = Real(target_bounds.upper[d]) - target_bounds.lower[d];
        span[d] = std::max(source_extent, target_extent);
#endif
    }
    const Simplex old = relative_vertices(source,source[0],scale);
    const Simplex current = relative_vertices(target,source[0],scale);
    Shape old_shape, current_shape;
    if (!old_shape.build(old) || !current_shape.build(current)) return std::nullopt;
#ifdef THREED
    // The inputs are doubles. Scale the coordinate tolerance by the
    // local extent of the simplex pair in each direction.
    Real margin[NDIMS];
    for (int d = 0; d < NDIMS; ++d) margin[d] = face_roundoff*(span[d]/scale);
    Plane planes[MAX_PLANE];
    Real tolerance[MAX_PLANE] = {};
    int plane_count = 0;
    for (int p = 0; p < N; ++p, ++plane_count)
        planes[plane_count] = current_shape.coefficient[p];
    for (int h = 0; h < half_space_count; ++h, ++plane_count)
        planes[plane_count] = scaled_plane(half_spaces[h], source, scale);
    // A cut supported only on a receiver face has zero volume. Test
    // support on the original vertices without padding internal cuts.
    if (!pad_faces) {
        for (int p = N; p < plane_count; ++p) {
            bool positive = false;
            for (const Point &vertex : current)
                if (evaluate(planes[p],vertex) > face_roundoff) { positive = true; break; }
            if (!positive) return SimplexOverlap{};
        }
    }
    for (int p = 0; pad_faces && p < plane_count; ++p) {
        tolerance[p] = face_roundoff;
        for (int d = 0; d < NDIMS; ++d)
            tolerance[p] += margin[d]*std::fabs(planes[p][d+1]);
    }
    // A Cartesian face fan can lose the thickness of a sliver even in
    // extended precision. Unchanged cells share a reference tetrahedron
    // even when remeshing has reordered the vertices.
    int donor_index[N];
    if (match_simplex_vertices(source,target,donor_index,0)) {
        return clip_matching_cell(old,donor_index,planes,tolerance,plane_count,
                                  std::fabs(compute_volume(target)),integrate_shape_products,
                                  integrate_first_moments);
    }
    return clip(old,old_shape,current_shape,planes,tolerance,plane_count,scale*scale*scale,integrate_shape_products,
                integrate_first_moments);
#else
    // One pass retains k of n vertices and adds at most 2*min(k,n-k)
    // crossings, even if roundoff splits the inside arc. Allow all LVIRA cuts.
    constexpr int capacity = [] {
        int bound = N;
        for (int p = 0; p < N + MAX_OVERLAP_HALF_SPACES; ++p) bound += bound / 2;
        return bound;
    }();
    Point vertices[2][capacity];
    std::copy(old.begin(), old.end(), vertices[0]);
    int count = N, active = 0;
    const Real dx = current[1][0]-current[0][0], dy = current[1][1]-current[0][1];
    const Real sense = std::copysign(Real{1},dx*(current[2][1]-current[0][1]) - dy*(current[2][0]-current[0][0]));
    const auto same_point = [](const Point &a, const Point &b) {
        for (int d = 0; d < NDIMS; ++d)
            if (std::fabs(a[d]-b[d]) > 4*std::numeric_limits<Real>::epsilon()*
                std::max(std::fabs(a[d]),std::fabs(b[d]))) return false;
        return true;
    };
    for (int p = 0; p < N + half_space_count; ++p) {
        const Point &start = current[(p+1)%N], &end = current[(p+2)%N];
        const Real ex = end[0]-start[0], ey = end[1]-start[1];
        Plane plane{};
        Real tolerance = 0;
        if (p >= N) {
            plane = scaled_plane(half_spaces[p - N], source, scale);
            // In the source frame |x_d| <= 1. Bound the signed-distance
            // roundoff on both sides of a cut in the same units as the
            // plane. A point contact must not transfer a wet corner.
            tolerance = 16*std::numeric_limits<Real>::epsilon()*
                (std::fabs(plane[0])+std::fabs(plane[1])+std::fabs(plane[2]));
        }
        const auto side = [&](const Point &q) {
            if (p >= N) {
                const Real value = evaluate(plane,q);
                return std::fabs(value) <= tolerance ? Real{0} : value;
            }
            const Real lhs = ex*(q[1]-start[1]), rhs = ey*(q[0]-start[0]);
            const Real det = lhs - rhs;
            const Real roundoff = 4*std::numeric_limits<Real>::epsilon()*(std::fabs(lhs)+std::fabs(rhs));
            return std::fabs(det) <= roundoff ? Real{0} : sense*det;
        };
        const Point *in = vertices[active];
        Point *out = vertices[1 - active];
        int kept = 0;
        const auto keep = [&](const Point &q) {
            if (kept && same_point(q,out[kept-1])) return;
            if (kept == capacity) die(EXIT_INTERNAL_ASSERT, "Triangle clip exceeds its vertex bound.");
            out[kept++] = q;
        };
        Point a = in[count - 1];
        Real av = side(a);
        for (int k = 0; k < count; ++k) {
            const Point &b = in[k];
            const Real bv = side(b);
            if ((av < 0 && bv > 0) || (av > 0 && bv < 0)) {
                const Real t = av / (av - bv);
                keep({a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])});
            }
            if (bv >= 0) keep(b);
            a = b;
            av = bv;
        }
        if (kept > 1 && same_point(out[0],out[kept-1])) --kept;
        if (kept < N) return result;
        count = kept;
        active = 1 - active;
    }
    const Point *polygon = vertices[active];
    for (int k = 1; k + 1 < count; ++k) {
        const Simplex piece = {polygon[0], polygon[k], polygon[k + 1]};
        const Real v = volume(piece)*(scale*scale);
        result.volume += v;
        if (v == 0 || (!integrate_shape_products && !integrate_first_moments)) continue;
        ShapeValues at_vertex[N];
        for (int j = 0; j < N; ++j)
            at_vertex[j].evaluate_at(piece[j],old_shape,current_shape);
        const ShapeValues *values[N] = {&at_vertex[0],&at_vertex[1],&at_vertex[2]};
        integrate_moments(v,values,integrate_shape_products,integrate_first_moments,result);
    }
    return result;
#endif
}

[[noreturn]] static void die_degenerate()
{
    die(EXIT_MESH_QUALITY, "Degenerate simplex in conservative remapping.");
}

} } // namespace overlap

SimplexOverlap simplex_overlap(ConstArrayIndirectAccessor old_coordinate,
                               ConstArrayIndirectAccessor new_coordinate,
                               bool integrate_shape_products, bool integrate_first_moments)
{
    const auto old_bounds = overlap::simplex_bounds(old_coordinate);
    const auto new_bounds = overlap::simplex_bounds(new_coordinate);
    if (overlap::disjoint(old_bounds, new_bounds)) return {};
    const auto result = overlap::intersect(old_coordinate, new_coordinate, old_bounds, new_bounds, nullptr, 0,
                                           integrate_shape_products, integrate_first_moments);
    if (!result) overlap::die_degenerate();
    return *result;
}

double clipped_simplex_volume(ConstArrayIndirectAccessor old_coordinate,
                              ConstArrayIndirectAccessor new_coordinate,
                              const HalfSpace *half_spaces, int count, double *donor_moment,
                              bool pad_faces)
{
    if (count > MAX_OVERLAP_HALF_SPACES)
        die(EXIT_INTERNAL_ASSERT, "Too many half-spaces for a simplex overlap.");
    const auto old_bounds = overlap::simplex_bounds(old_coordinate);
    const auto new_bounds = overlap::simplex_bounds(new_coordinate);
    const auto result = overlap::disjoint(old_bounds, new_bounds) ? SimplexOverlap{} :
        overlap::intersect(old_coordinate, new_coordinate, old_bounds, new_bounds, half_spaces, count,
                           false, donor_moment != nullptr, pad_faces);
    if (!result) overlap::die_degenerate();
    if (donor_moment)
        std::copy_n(result->donor_moment, NODES_PER_ELEM, donor_moment);
    return result->volume;
}

void corner_overlaps(ConstArrayIndirectAccessor donor, ConstArrayIndirectAccessor target,
                     double (&volume)[NODES_PER_ELEM][NODES_PER_ELEM], bool pad_faces)
{
    // The part of a simplex lumped to vertex i has N_i >= N_j for
    // every other barycentric coordinate. These planes divide it into
    // equal volumes even on a skew mesh.
    using namespace overlap;
    static_assert(2*NDIMS <= MAX_OVERLAP_HALF_SPACES);
    auto partition = [](ConstArrayIndirectAccessor x, HalfSpace (&cuts)[N][NDIMS]) {
        Simplex points;
        Real scale = 0;
        for (int i = 0; i < N; ++i)
            for (int d = 0; d < NDIMS; ++d) {
                points[i][d] = Real(x[i][d])-x[0][d];
                scale = std::max(scale,std::fabs(points[i][d]));
            }
        for (auto &point : points)
            for (auto &v : point) v /= scale;
        Shape shape;
        if (!shape.build(points)) die(EXIT_MESH_QUALITY,"Degenerate simplex in corner transfer.");
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                auto &plane = cuts[i][j-(j>i)];
                const auto a = shape.coefficient[i], b = shape.coefficient[j];
                plane.offset = a[0]-b[0];
                for (int d = 0; d < NDIMS; ++d) {
                    plane.origin[d] = x[0][d];
                    plane.normal[d] = (a[d+1]-b[d+1])/scale;
                }
            }
    };
    HalfSpace source[N][NDIMS], destination[N][NDIMS], cuts[2*NDIMS];
    partition(donor,source);
    partition(target,destination);
    for (int i = 0; i < N; ++i) {
        std::copy_n(destination[i],NDIMS,cuts);
        for (int j = 0; j < N; ++j) {
            std::copy_n(source[j],NDIMS,cuts+NDIMS);
            volume[i][j] = clipped_simplex_volume(donor,target,cuts,2*NDIMS,nullptr,pad_faces);
        }
    }
}

// Thin cells far from the origin can match by coordinates alone. Require
// full coverage within the remap tolerance, including the face padding.
static bool confirm_matching_donor(int donor, ConstArrayIndirectAccessor source,
                                   ConstArrayIndirectAccessor target, bool first_moments,
                                   std::vector<CellOverlap> &overlaps)
{
    if (!match_simplex_vertices(source,target)) return false;
    const auto row = simplex_overlap(source,target,false,first_moments);
    const double volume = std::fabs(compute_volume(target));
    if (!(row.volume > 0) || overlap_exceeds_cell_volume(row.volume,volume) ||
        overlap_exceeds_cell_volume(volume,row.volume))
        return false;
    overlaps.assign(1,{donor,row});
    return true;
}

void visit_cell_overlaps(const array_t &old_coordinate, const conn_t &old_connectivity,
                         const array_t &new_coordinate, const conn_t &new_connectivity,
                         bool integrate_shape_products, bool integrate_first_moments,
                         const std::function<void(int, const std::vector<CellOverlap> &, double)> &visit,
                         const int_vec *nearest_old_cell)
{
    // Centroid of a simplex and the radius about it that encloses the simplex.
    auto enclose = [](const auto &coordinate, double center[NDIMS]) {
        double radius2 = 0;
        for (int d = 0; d < NDIMS; ++d) {
            center[d] = 0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) center[d] += coordinate[j][d]/NODES_PER_ELEM;
        }
        for (int j = 0; j < NODES_PER_ELEM; ++j) {
            double distance2 = 0;
            for (int d = 0; d < NDIMS; ++d) distance2 += (coordinate[j][d]-center[d])*(coordinate[j][d]-center[d]);
            radius2 = std::max(radius2,distance2);
        }
        return std::sqrt(radius2);
    };
    const int count = old_connectivity.size();
    array_t centers(count);
    double_vec radii(count, 0.0);
    std::vector<overlap::Bounds> bounds(count);
    // A power-of-two group bounds the search radius by donors of similar size.
    // A large donor widens only its own group's query.
    struct DonorGroup {
        int_vec elements;
        double radius = 0;
        array_t points;
        PointCloud cloud{points};
        std::unique_ptr<NANOKDTree> tree;
    };
    std::map<int, DonorGroup> groups;
    for (int e = 0; e < count; ++e) {
        const auto coordinate = old_coordinate.view_const(old_connectivity[e]);
        double center[NDIMS];
        const double radius = enclose(coordinate, center);
        radii[e] = radius;
        bounds[e] = overlap::simplex_bounds(coordinate);
        for (int d = 0; d < NDIMS; ++d) centers[e][d] = center[d];
        DonorGroup &group = groups[std::ilogb(radius)];
        group.radius = std::max(group.radius,radius);
        group.elements.push_back(e);
    }
    for (auto &entry : groups) {
        DonorGroup &group = entry.second;
        group.points.resize(group.elements.size());
        for (std::size_t i = 0; i < group.elements.size(); ++i)
            for (int d = 0; d < NDIMS; ++d) group.points[i][d] = centers[group.elements[i]][d];
        group.tree = std::make_unique<NANOKDTree>(NDIMS,group.cloud);
    }
    // A remesh can return a shared vertex a few ulp off. MMG scales the mesh to a unit box and back, so
    // these are ulp of the extent of the mesh. The factor is that of match_simplex_vertices().
    double vertex_shift = 0;
    for (std::size_t n = 0; n < old_coordinate.size(); ++n)
        for (int d = 0; d < NDIMS; ++d) vertex_shift = std::max(vertex_shift, std::fabs(old_coordinate[n][d]));
    vertex_shift *= 16 * std::numeric_limits<double>::epsilon();
    using Candidate = nanoflann::ResultItem<std::uint32_t,double>;
    std::vector<Candidate> candidates, nearby;
    // The threads find the overlaps of a block of cells. The visits follow one by one in the order
    // of the cells, which fixes the sums. The size of the block bounds the memory of the overlaps:
    // about 3 MB in 3D with 14 overlaps per cell. Blocks of 4096 cells were not faster. The 8 cells
    // that a thread takes at a time are untuned.
    const int block_size = 1024;
    const int cell_count = new_connectivity.size();
    std::vector<std::vector<CellOverlap>> overlaps(std::min(block_size, cell_count));
    double_vec covered_volume(overlaps.size());
    for (int begin = 0; begin < cell_count; begin += block_size) {
        int end = std::min(begin + block_size, cell_count);
        int degenerate = 0;
        #pragma omp parallel for default(none) schedule(dynamic, 8) reduction(|:degenerate) \
            firstprivate(begin, end, vertex_shift, candidates, nearby) \
            shared(nearest_old_cell, old_coordinate, old_connectivity, new_coordinate, new_connectivity, integrate_shape_products, \
                   integrate_first_moments, enclose, radii, bounds, groups, overlaps, covered_volume)
        for (int e = begin; e < end; ++e) {
            auto &found = overlaps[e-begin];
            const auto coordinate = new_coordinate.view_const(new_connectivity[e]);
            if (nearest_old_cell && !integrate_shape_products && e < static_cast<int>(nearest_old_cell->size())) {
                const int old = (*nearest_old_cell)[e];
                if (old >= 0 && old < static_cast<int>(old_connectivity.size()) &&
                    confirm_matching_donor(old,old_coordinate.view_const(old_connectivity[old]),
                                           coordinate,integrate_first_moments,found)) {
                    covered_volume[e-begin] = found.front().intersection.volume;
                    continue;
                }
            }
            const auto target_bounds = overlap::simplex_bounds(coordinate);
            double center[NDIMS];
            const double local_radius = enclose(coordinate,center);
#ifdef THREED
            // Reuse the target planes across the donor search.
            const auto target = overlap::relative_vertices(coordinate,coordinate[0],1);
            overlap::Shape shape;
            const bool valid = shape.build(target);
#endif
            candidates.clear();
            for (const auto &entry : groups) {
                const DonorGroup &group = entry.second;
                const double reach = (group.radius+local_radius)*(1+1e-12);
                group.tree->radiusSearch(center,reach*reach,nearby,nanoflann::SearchParameters(0,false));
                for (const Candidate &item : nearby) {
                    const int old = group.elements[item.first];
                    const double bound = (radii[old]+local_radius)*(1+1e-12);
                    if (item.second > bound*bound || overlap::disjoint(bounds[old],target_bounds)) continue;
#ifdef THREED
                    if (valid && overlap::separated(shape,target,coordinate[0],
                                                   old_coordinate.view_const(old_connectivity[old]),
                                                   local_radius+radii[old])) continue;
#endif
                    candidates.emplace_back(old,item.second);
                }
            }
            std::sort(candidates.begin(),candidates.end(),[](const Candidate &a, const Candidate &b) {
                return a.second < b.second || (a.second == b.second && a.first < b.first);
            });

            const double receiver_volume = std::fabs(compute_volume(coordinate));
            const auto integrate = [&](bool pad_faces) {
                found.clear();
                double covered = 0;
                for (const auto &candidate : candidates) {
                    const int old = candidate.first;
                    const auto source = old_coordinate.view_const(old_connectivity[old]);
                    const auto intersection = overlap::intersect(source, coordinate, bounds[old], target_bounds,
                        nullptr, 0, integrate_shape_products, integrate_first_moments, pad_faces);
                    // A strip between cells that only touch must not seed a trace of the old cell's material or
                    // pores. In thin cells the bound on the strip can exceed the cell, so an overlap above 1e-6
                    // of the smaller cell always counts. The 1e-6 is untuned: strips reached 3e-8 of cells 1e4
                    // times thinner than long. Thinner cells can keep a strip.
                    if (!intersection) {
                        degenerate = 1;
                    } else if (intersection->volume > std::min(overlap::touching_volume(bounds[old], target_bounds, vertex_shift),
                                   1e-6 * std::min(receiver_volume, std::fabs(compute_volume(source))))) {
                        found.push_back({old, *intersection});
                        found.back().intersection.pad_faces = pad_faces;
                        covered += intersection->volume;
                    }
                }
                return covered;
            };
            double &cell_volume = covered_volume[e-begin];
            cell_volume = integrate(true);
#ifdef THREED
            // Padding measured on a large donor can overfill a small receiver.
            // Recompute all moments on the same exact faces before testing for overlap.
            if (overlap_exceeds_cell_volume(cell_volume, receiver_volume))
                cell_volume = integrate(false);
#endif
        }
        if (degenerate) overlap::die_degenerate();
        for (int e = begin; e < end; ++e) visit(e, overlaps[e-begin], covered_volume[e-begin]);
    }
}

bool match_simplex_vertices(ConstArrayIndirectAccessor old, ConstArrayIndirectAccessor current,
                            int *current_to_old)
{
    double scale = 0;
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        for (int d = 0; d < NDIMS; ++d)
            scale = std::max({scale,std::fabs(old[i][d]),std::fabs(current[i][d])});
    // A stationary vertex can round during boundary reconstruction.
    const double tolerance = 16*std::numeric_limits<double>::epsilon()*scale;
    return match_simplex_vertices(old,current,current_to_old,tolerance);
}


int matching_cell_donor(const std::vector<CellOverlap> &overlaps, ConstArrayIndirectAccessor cell,
                        const array_t &old_coord, const conn_t &old_connectivity,
                        int *current_to_old)
{
    const auto largest = std::max_element(overlaps.begin(),overlaps.end(),
        [](const auto &a, const auto &b) { return a.intersection.volume < b.intersection.volume; });
    if (largest == overlaps.end()) return -1;
    const int old = largest->donor;
    return match_simplex_vertices(old_coord.view_const(old_connectivity[old]),cell,current_to_old) ? old : -1;
}

int covering_donor(const std::vector<CellOverlap> &overlaps, double volume)
{
    for (const auto &[donor, intersection] : overlaps)
        if (intersection.volume >= (1 - 1e-12) * volume) return donor;
    return -1;
}

double project_cell_average(const std::vector<CellOverlap> &overlaps, const double_vec &donor_value,
                            double covered_volume, double uncovered_volume, double exterior_value)
{
    const int whole = covering_donor(overlaps, covered_volume + uncovered_volume);
    if (whole >= 0) return donor_value[whole];
    double integral = 0;
    for (const auto &[donor, intersection] : overlaps)
        integral += intersection.volume * donor_value[donor];
    if (uncovered_volume > 0)
        integral += uncovered_volume * exterior_value;
    return integral / (covered_volume + uncovered_volume);
}
