#include <algorithm>
#include <array>
#include <cstdint>
#include <climits>
#include <cmath>
#include <vector>
#include <limits>
#include <iostream>
#include <map>
#include <memory>

#include "constants.hpp"
#include "parameters.hpp"
#include "mpi_simulation.hpp"
#include "matprops.hpp"
#include "utils.hpp"
#include "geometry.hpp"
#include "remesh-scratch.hpp"
#include "ic.hpp"
#include "fields.hpp"
#include "hydraulics.hpp"
#include "bc.hpp"
#include "mesh.hpp"
#include "output.hpp"
#include "compaction_flow.hpp"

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

void update_element_volumes(Variables &var)
{
    std::swap(var.volume, var.volume_old);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Volume, var)) return;
#endif
    compute_volume(*var.coord, *var.connectivity, *var.volume, mpi_element_end(var));
}

void update_elem_centroid(const Variables &var, array_t &coord_e)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Centroid, var, 0.0)) return;
#endif
    PROFILE_RANGE_DETAIL(__FUNCTION__);

    double inv_n = 1.0 / NODES_PER_ELEM;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, coord_e, inv_n)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e=0; e<var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        ArrayAccessor c = coord_e[e];
        for (int d=0; d<NDIMS; ++d)
            c[d] = 0.0;
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            ConstArrayAccessor x = (*var.coord)[conn[i]];
            for (int d=0; d<NDIMS; ++d)
                c[d] += x[d];
        }
        for (int d=0; d<NDIMS; ++d)
            c[d] *= inv_n;
    }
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


void smooth_elem_field(const Variables &var, double_vec &efield,
                       double_vec &ntmp, double_vec &etmp)
{
    const int mpi_ee = mpi_element_end(var), mpi_ne = mpi_node_end(var);
    PROFILE_RANGE(__FUNCTION__);
    // Volume-weighted lump of the element field onto the nodes (same as compute_dvoldt step 1).
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, efield, etmp) firstprivate(mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ee)
    for (int e = 0; e < mpi_ee; ++e)
        etmp[e] = efield[e] * (*var.volume)[e];
    mpi_sync(var, etmp, MpiEntity::Element);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, ntmp, etmp) firstprivate(mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ne)
    for (int n = 0; n < mpi_ne; ++n) {
        ntmp[n] = 0.0;
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i)
            ntmp[n] += etmp[sup[i]];
        ntmp[n] /= (*var.volume_n)[n];
    }
    mpi_sync(var, ntmp, MpiEntity::Node);

    // Average the nodal values back onto the elements (same as compute_edvoldt), in place.
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, efield, ntmp) firstprivate(mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ee)
    for (int e = 0; e < mpi_ee; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double s = 0.0;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            s += ntmp[conn[i]];
        efield[e] = s / NODES_PER_ELEM;
    }
}


// The NMD drift of the total form, d = ln(V/V_ref) - Pi[ln(V/V_ref)], with Pi = smooth_elem_field
// (the rules: the drift block in dynearthsol.cxx). smooth_elem_field works in place, so the log
// is recomputed rather than buffered -- cheaper than another per-element field.
void update_nmd_drift(const Variables &var, double_vec &vol_drift)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::NmdDrift, var, 0.0)) return;
#endif
    const int mpi_ee = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vol_drift) firstprivate(mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ee)
    for (int e = 0; e < mpi_ee; ++e)
        vol_drift[e] = std::log((*var.volume)[e] / (*var.vol_ref)[e]);
    smooth_elem_field(var, vol_drift, *var.ntmp, *var.etmp);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vol_drift) firstprivate(mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ee)
    for (int e = 0; e < mpi_ee; ++e)
        vol_drift[e] = std::log((*var.volume)[e] / (*var.vol_ref)[e]) - vol_drift[e];
    mpi_sync(var, vol_drift, MpiEntity::Element);
}


void smooth_elem_field_masked(const Variables &var, double_vec &efield,
                              double_vec &ntmp, double_vec &etmp,
                              const double_vec &gate)
{
    PROFILE_RANGE(__FUNCTION__);
    // Same NMD operator as smooth_elem_field, restricted to the UNGATED set (gate[e] <= 0.5):
    // gated elements neither lend nor receive (lump weight 0, nodal volume rebuilt from the
    // ungated support) and keep their own value. Conservative on the ungated set in the same
    // sense as the unmasked operator (sum_n ntmp[n]*vol_n_masked[n] = sum_ungated(vol*efield)).
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, efield, etmp, gate)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e)
        etmp[e] = (gate[e] > 0.5) ? 0.0 : efield[e] * (*var.volume)[e];

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, ntmp, etmp, gate)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n) {
        double s = 0.0, v = 0.0;
        const int nsup = var.support.size(n);
        const int* sup = var.support.patch(n);
        for (int i = 0; i < nsup; ++i) {
            const int e = sup[i];
            if (gate[e] > 0.5) continue;
            s += etmp[e];
            v += (*var.volume)[e];
        }
        // volume_n is the PLAIN support volume sum (compute_mass), so the masked lump divides by
        // the masked sum as-is (no /NODES_PER_ELEM).
        ntmp[n] = (v > 0.0) ? s / v : 0.0;
    }

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, efield, ntmp, gate)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e = 0; e < var.nelem; ++e) {
        if (gate[e] > 0.5) continue;
        ConstConnAccessor conn = (*var.connectivity)[e];
        double s = 0.0;
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            s += ntmp[conn[i]];
        efield[e] = s / NODES_PER_ELEM;
    }
}


void smooth_strain_rate(const Variables &var, tensor_t& strain_rate,
                        double_vec &ntmp, double_vec &etmp)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::SmoothStrainRate, var, 0.0)) return;
#endif
    const int mpi_ee = mpi_element_end(var), mpi_ne = mpi_node_end(var);
    PROFILE_RANGE(__FUNCTION__);
    // Apply the NMD smoothing operator (see smooth_elem_field) to each strain-rate
    // component independently. Called on the step right after a remesh, where the
    // velocity interpolated onto the new mesh can leave a noisy element strain rate.
    for (int d = 0; d < NSTR; ++d) {
        // Volume-weighted lump of the component from the elements onto the nodes.
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, strain_rate, etmp, d) firstprivate(mpi_ee)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ee)
        for (int e = 0; e < mpi_ee; ++e)
            etmp[e] = strain_rate[e][d] * (*var.volume)[e];
        mpi_sync(var, etmp, MpiEntity::Element);

#ifndef ACC
        #pragma omp parallel for default(none) shared(var, ntmp, etmp) firstprivate(mpi_ne)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ne)
        for (int n = 0; n < mpi_ne; ++n) {
            ntmp[n] = 0.0;
            const int nsup = var.support.size(n);
            const int* sup = var.support.patch(n);
            for (int i = 0; i < nsup; ++i)
                ntmp[n] += etmp[sup[i]];
            ntmp[n] /= (*var.volume_n)[n];
        }
        mpi_sync(var, ntmp, MpiEntity::Node);

        // Average the nodal values back onto the elements, in place.
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, strain_rate, ntmp, d) firstprivate(mpi_ee)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ee)
        for (int e = 0; e < mpi_ee; ++e) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            double s = 0.0;
            for (int i = 0; i < NODES_PER_ELEM; ++i)
                s += ntmp[conn[i]];
            strain_rate[e][d] = s / NODES_PER_ELEM;
        }
    }
    mpi_sync(var, strain_rate, MpiEntity::Element);
}


// The N2 mask of NMD_stress: an element with an open void, or a DRY element (phi < porosity_min) whose plastic return
// ended on the tension cutoff (deform_type 3, set by update_stress this step). Only freezing (fluid_source.melting_law)
// takes phi below porosity_min, and there the compaction viscosity sits at its cap: a dry element cannot relax an
// increment NMD lends it, so a dry cutoff hinge loads the dry roof beside it until the roof fails.
// DEV(open, 2026-12-01): one rift arm still fails deep after a remesh with this rule; 3D untested; a +10 %
//   shallow-melt shift is unattributed (doc/dev/compaction-flow-cavitation.md, known-limits).
#pragma acc routine seq
static inline bool nmd_excluded(const Variables &var, int e, double phi_min)
{
    return (*var.cf_phi_vap)[e] > 0.0 || ((*var.deform_type)[e] == 3 && (*var.porosity)[e] < phi_min);
}


void NMD_stress(const Param &param, const Variables &var, tensor_t& stress, double_vec &dp_nd,
                double_vec &etmp, double_vec *stressyy)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Nmd, var, stressyy ? 1 : 0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);
    // dp_nd is the pressure change, weighted by the element volume,
    // lumped onto the nodes.
    //
    // control.compaction_cavitation_nmd_exclude (N2, doc/dev/compaction-flow-cavitation.md): an element with an open void, or a dry
    // element on the tension cutoff (nmd_excluded), neither lends nor receives. Tension-cutoff returns then
    // do not pump compression into a voided element, and a dry cutoff hinge does not pump it into the dry
    // roof beside it, which has no compaction path to relax it. Wet cutoff elements still take part. A
    // node touching an excluded element averages over the other elements only (conservative on that set,
    // as smooth_elem_field_masked); every other node keeps the plain sum.
    bool n2 = param.control.compaction_cavitation_nmd_exclude; // non-const: gcc 8 rejects const in shared()
    double phi_min = param.mat.porosity_min;          // non-const: named in shared() (gcc 8)

#ifndef ACC
    #pragma omp parallel for default(none) shared(var,etmp,n2,phi_min) firstprivate(mpi_eb,mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee)
    for (int e=mpi_eb; e<mpi_ee;e++) {
        etmp[e] = (n2 && nmd_excluded(var, e, phi_min)) ? 0.0 : (*var.dpressure)[e] * (*var.volume)[e];
    }

    mpi_sync(var, etmp, MpiEntity::Element);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var,dp_nd,etmp,n2,phi_min) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int n=mpi_nb; n<mpi_ne;n++) {
        const int npatch = var.support.size(n);
        const int* patch = var.support.patch(n);
        double acc = 0, vopen = 0;
        bool touched = false;
        for (int i=0; i<npatch; ++i) {
            const int e = patch[i];
            acc += etmp[e];
            if (n2) {
                if (nmd_excluded(var, e, phi_min)) touched = true;
                else vopen += (*var.volume)[e];
            }
        }
        dp_nd[n] = touched ? (vopen > 0.0 ? acc / vopen : 0.0) : acc / (*var.volume_n)[n];
    }

    // Pair-owned elements take the mean write; safe only with control.compaction_solid_vel_state. The
    // operator conserves volume: sum V_e*ddp = 0.
    // DEV(tried, 2026-08-21): the writes without compaction_solid_vel_state re-armed the ~8-kyr detonation
    //   (doc/dev/compaction-flow.md, nmd-pair-write).

    // dp_el is the averaged (i.e. smoothed) dp_nd on the element.
    mpi_sync(var, dp_nd, MpiEntity::Node);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, dp_nd, stress, stressyy, n2, phi_min) \
        firstprivate(mpi_eb,mpi_ee)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async \
        firstprivate(mpi_eb,mpi_ee)
    for (int e=mpi_eb; e<mpi_ee; ++e) {
        if (n2 && nmd_excluded(var, e, phi_min)) continue;   // N2: keeps its own increment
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

// # of max spr fields, 5 for 2D, 7 for 3D
#define MAX_SPR_FIELDS (NDIMS*2+1)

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
                                         * std::exp(-std::sqrt(km*km + kn*kn) * d);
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
                          const SurfaceReference &surface, RemeshScratch &rs)
{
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

        // fluid_pressure is stored compression-POSITIVE (pf > 0 at depth),
        // the OPPOSITE sign convention to the stress above. To center it to a small
        // residual before SPR we therefore SUBTRACT the reference lithostat p_ref = ref_pressure(z)
        // (the stress path adds p_ref because stress is compression-negative). Restored in spr_node_to_elem.
        if (param.control.is_compaction_flow())
            (*var.fluid_pressure)[e] -= reference;
    }

    #pragma acc wait

}


void spr_elem_to_node(const Param &param, const Variables &var,
                      const tensor_t &stress, const double_vec *stressyy,
                      tensor_t *stress_n, double_vec *stressyy_n, double_vec *pf_n)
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

    // pf_n: the fluid pressure rides along; null for a stress without one (the averaged stress).
    if (param.control.is_compaction_flow() && pf_n)
        add_field_ptr(var.fluid_pressure->data(), pf_n->data());

    // Compute SPR-recovered nodal stresses from element-centroid stresses on the old mesh.
    // Uses Zienkiewicz-Zhu superconvergent patch recovery with linear polynomial basis [1, x, y].
    // call the fused SPR kernel for all registered fields
    spr_fused_fields(var, in_ptrs, in_strides, out_ptrs, out_strides, num_fields);

    #pragma acc wait

}

static void spr_node_to_elem(const Param &param, const Variables &var,
                             const SurfaceReference &surface, const RemeshScratch &rs,
                             tensor_t *stress_n, const double_vec *stressyy_n,
                             const double_vec *pore_excess, tensor_t *stress, double_vec *stressyy,
                             double_vec *fluid_pressure)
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
    // fluid_pressure null: no fluid pressure.
    const bool pin_pf = param.control.is_compaction_flow() && fluid_pressure;
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, surface, stress_n) \
            firstprivate(sea_level, rho_w_g, pin_pf)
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
        if (pin_pf)
            (*var.pf_n)[n] = -p_ref_node;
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

    // Material contacts: the one-ring patch fit smears the P_e step across a contact (pf is
    // continuous there, so P_e is the casualty). An element node-adjacent to another dominant
    // material keeps its NN stress and pf. Needs the NEW mesh's elemmarkers and support:
    // remap_markers and create_support precede this call. Single-material meshes: no contact.
    // Compaction flow only (the P_e step is its); a run without it keeps master's blend.
    std::vector<char> contact(var.nelem, 0);
    if (param.control.is_compaction_flow()) {
        std::vector<int> dom(var.nelem, 0);
        for (int e = 0; e < var.nelem; ++e)
            for (int m = 1; m < param.mat.nmat; ++m)
                if ((*var.elemmarkers)[e][m] > (*var.elemmarkers)[e][dom[e]]) dom[e] = m;
        for (int e = 0; e < var.nelem; ++e) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            for (int k = 0; k < NODES_PER_ELEM && !contact[e]; ++k) {
                const int npatch = var.support.size(conn[k]);
                const int *patch = var.support.patch(conn[k]);
                for (int j = 0; j < npatch; ++j)
                    if (dom[patch[j]] != dom[e]) { contact[e] = 1; break; }
            }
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
    #pragma omp parallel for default(none) shared(param, var, stress, stressyy, stress_nn, stressyy_nn, contact, \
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
            const double w = contact[e] ? 1.0 : (*spr_blend_weight)[e];
            for (int d = 0; d < NSTR; ++d)
                s[d] = w * s_nn[d] + (1.0 - w) * s[d];
            if (stressyy)
                (*stressyy)[e] = w * stressyy_nn[e] + (1.0 - w) * (*stressyy)[e];
        }
    }
    // Drain the async loop above: it reads stress_nn and stressyy_nn, which return frees.
    #pragma acc wait

    if (pin_pf) {
        // Untouched elements (remesh_is_changed == 0) keep the NN-remapped
        // pre-remesh pf VERBATIM (the p_ref round trip below is bit-exact there, like the
        // stress); only CHANGED elements take the SPR nodal average. No Deborah blend --
        // that weight is the solid Maxwell memory, not pf's (tau = S_f*zeta).
#ifndef ACC
        #pragma omp parallel for default(none) shared(param, var, fluid_pressure, contact, remesh_is_changed)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int e = 0; e < var.nelem; ++e) {
            if ((*remesh_is_changed)[e] == 0 || contact[e]) continue;   // contact: NN pf
            ConstConnAccessor conn = (*var.connectivity)[e];
            double s_pf = 0.0;
            #pragma acc loop seq
            for (int k = 0; k < NODES_PER_ELEM; ++k)
                s_pf += (*var.pf_n)[conn[k]];
            (*fluid_pressure)[e] = s_pf / NODES_PER_ELEM;
        }
    }
    // stress_nn / stressyy_nn / contact are locals read by the async kernels above: drain before they die.
    #pragma acc wait

}


void restore_stress_from_ref(const Param &param, const Variables &var,
                             const SurfaceReference &surface, const RemeshScratch &rs,
                             tensor_t *stress, double_vec *stressyy, double_vec *fluid_pressure,
                             bool averaged)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // Restore total stress using the reference loads of the receiving elements.
    // The window average already contains the pore load of each sample in time.
    const double_vec *pore_excess = averaged ? nullptr : remesh_pore_excess(param, var);
    tensor_t *stress_n = averaged ? rs.avg_stress_n.get() : rs.stress_n.get();
    if (stress_n)
        spr_node_to_elem(param, var, surface, rs, stress_n, rs.stressyy_n.get(),
                         pore_excess, stress, stressyy, fluid_pressure);

    const int_vec *remesh_is_changed = rs.remesh_is_changed.get();
    const double_vec *spr_p_ref_old = rs.spr_p_ref_old.get();
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, stress, stressyy, fluid_pressure, surface, \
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

        // Restore the reference lithostat p_ref = ref_pressure(z) for the compression-positive pf
        // at the NEW element depth (mirror of the SUBTRACT in spr_elem_to_node).
        if (param.control.is_compaction_flow() && fluid_pressure)
            (*fluid_pressure)[e] += p_ref;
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
            static_cast<double>(c.has_darcy_thermal_buoyancy)};
}

MassScaling compute_mass_scaling(const Param& param, double visc_min,
                                 double vel_bc, double vel_global)
{
    // See the struct comment in geometry.hpp for the two velocity scales.
    // Pure function of scalars so tests.cxx:test_mass_scaling() can exercise
    // it without constructing Variables/MatProps.
    MassScaling scaling;
    // control.strain_inert_vbc_fallback (when > 0) floors the velocity of the strain_inert
    // pseudo speed: at a tiny true velocity (the first buoyancy
    // step) rho_inert = pwave/pseudo_speed^2 would explode and freeze the convection
    // bootstrap. rho_cap stays on the true velocity; dt_advection and
    // speed_atp keep the true velocity too.
    double vel_mass = vel_global;
    if (param.control.strain_inert > 0 && param.control.strain_inert_vbc_fallback > 0)
        vel_mass = std::max(vel_global, param.control.strain_inert_vbc_fallback);
    if (param.control.strain_inert > 0) {
        // strain-based scaling: pseudo speed from strain tolerance per step
        scaling.speed_mass = vel_mass / param.control.strain_inert;
    }
    else {
        scaling.speed_mass = vel_bc * param.control.inertial_scaling;
    }
    scaling.speed_atp = vel_global * param.control.inertial_scaling;
    // Reynolds limiter: densities above this cap imply pseudo Re > xReyn,
    // i.e. fictitious inertia no longer negligible vs viscous forces.
    scaling.rho_cap = (param.control.xReyn > 0) ?
        param.control.xReyn * visc_min
            / (vel_global * param.mesh.zlength) :
        0.0;
    return scaling;
}


// control.dt_collapse_factor tripped: name the fastest element (compute_dt's vmax is an element-centroid
// speed), write the still-finite state and stop. Failure path only, so the serial scan is fine.
[[noreturn]] static void die_dt_collapse(const Param& param, Variables& var, const array_t& vel,
                                         double dt_elastic, double minl)
{
    int emax = 0;
    double v2max = -1.0;
    for (int e = 0; e < var.nelem; ++e) {
        double v2 = 0.0;
        for (int d = 0; d < NDIMS; ++d) {
            double vd = 0.0;
            for (int j = 0; j < NODES_PER_ELEM; ++j) vd += vel[(*var.connectivity)[e][j]][d];
            vd /= NODES_PER_ELEM;
            v2 += vd * vd;
        }
        if (v2 > v2max) { v2max = v2; emax = e; }
    }
    double xc[NDIMS] = {0.0};
    for (int j = 0; j < NODES_PER_ELEM; ++j)
        for (int d = 0; d < NDIMS; ++d)
            xc[d] += (*var.coord)[(*var.connectivity)[emax][j]][d] / NODES_PER_ELEM;
    std::cerr << "Error: dt_elastic collapsed at step " << var.steps << " (t = " << var.time / YEAR2SEC
              << " yr): " << dt_elastic << " s, more than control.dt_collapse_factor = "
              << param.control.dt_collapse_factor << " times below the previous output interval's minimum "
              << var.dt_elastic_ref << " s.\n"
              << "  vmax = " << var.max_global_vel_mag << " m/s, fastest element " << emax << " at (";
    for (int d = 0; d < NDIMS; ++d) std::cerr << (d ? ", " : "") << xc[d];
    std::cerr << "); min element height " << minl << " m.\n"
              << "  The strain_inert pseudo-mass scales as 1/vmax^2, so a force that motion does not relax\n"
              << "  accelerates without bound: look for a failing block or an open void near that element.\n"
              << "  Writing the current state; control.dt_collapse_factor = 0 disables this check.\n";
    var.output->write_exact_error(var);
    die(EXIT_RUNTIME_NAN);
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
    double dt_thermal_advection = std::numeric_limits<double>::max();
    // Compaction flow (McKenzie) pf limits, reduced separately and combined below the loop (min is exact):
    double dt_cf = std::numeric_limits<double>::max();        // diffusion bound x the guarded factor
    double dt_cf_diff = std::numeric_limits<double>::max();   // diffusion bound 0.5*h^2/D_h, unscaled
    double dt_cf_rate = std::numeric_limits<double>::max();   // porosity-rate and rock-melt caps
    // Retired pf-coupling limit: always DBL_MAX, printed only so the dt-dump column layout holds.
    const double dt_pe_retired = std::numeric_limits<double>::max();
    double dt_tadv = std::numeric_limits<double>::max();   // compaction-flow thermal-advection Courant (GLOBAL dt)
    double minl = std::numeric_limits<double>::max();
    // rheology_type = viscous: its stress 2*eta*edot has no elastic bound, so the pseudo-mass
    // Courant dt does not cover it -- dt_viscous does, from these two element minima.
    const bool viscous_only = param.mat.rheol_type == MatProps::rh_viscous &&
                              param.control.is_quasi_static &&
                              !param.control.use_global_velocity_scaling;
    const double shear_share = (param.control.strain_inert > 0) ? 4.0 / 3.0 : 0.0;
    double visc_mod_h2 = std::numeric_limits<double>::max();   // min of modulus*h^2/eta
    double visc_h2 = std::numeric_limits<double>::max();       // min of h^2/eta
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

    // Prescribed conversion point source (fluid_source.gaussian_rate): its |Gamma_v| is a porosity
    // rate like |div q|, so it must feed the same compaction_dphi_frac cap (same field as the
    // porosity/pf sources -- built through the one setup function).
    CfMeltSrc msrc = cf_melt_src_setup(param, var.time);
    // rock-melt relaxation times [s]; non-const: gcc 8 rejects const in shared()
    double rm_tau_m = param.bc.melt_time_in_yr * YEAR2SEC;
    double rm_tau_f = param.bc.freeze_time_in_yr * YEAR2SEC;
    double phi_st = cf_storage_phi_floor(param, 0.0);   // the fluid row's floor: raw phi unless rock melting
    double cfl_f = var.cf_cfl_eff;   // control.compaction_cfl_factor after the residual guard
    // The pseudo-mass CFL bounds the SOLID momentum integration: under compaction_solid_vel_state vel_s is
    // the integrated state and the field the mesh moves with. The mixture adds phi_n*v_d, whose
    // explicit terms dt_cf and dt_tadv bound separately; read here, a melt burst would shrink dt
    // and lighten the solid pseudo-mass.
    const array_t* vel_cfl = (param.control.is_compaction_flow() && param.control.compaction_solid_vel_state)
                           ? var.vel_s : var.vel;

#ifndef ACC
    const bool uses_ti = !param.mat.ti_stiffness.empty() || !param.mat.ti_viscosity_ratios.empty();
    #pragma omp parallel for reduction(min:minl, dt_maxwell, dt_rsf, dt_diffusion, dt_hydro_wave, hydro_wave_length, hydro_wave_floor, dt_thermal_advection, dt_cf, dt_cf_diff, dt_cf_rate, dt_tadv, global_dt_min, visc_mod_h2, visc_h2) \
        reduction(max: global_max_vem, hydro_diffusivity) reduction(+: nan_elem_count) \
        default(none) shared(param, var, msrc, rm_tau_m, rm_tau_f, phi_st, cfl_f, vel_cfl) firstprivate(rsf_dtheta_max,drained_wave_limit,fixed_step,mpi_eb,mpi_ee,mpi_nb,mpi_ne,uses_ti,viscous_only,shear_share)
    // No private() clause needed: vx/vy/vz_element are declared inside the loop.
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(min:minl, dt_maxwell, dt_rsf, dt_diffusion, dt_hydro_wave, hydro_wave_length, hydro_wave_floor, dt_thermal_advection, dt_cf, dt_cf_diff, dt_cf_rate, dt_tadv, global_dt_min, visc_mod_h2, visc_h2) \
        reduction(max: global_max_vem, hydro_diffusivity) reduction(+: nan_elem_count) async firstprivate(drained_wave_limit,fixed_step,mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee; ++e) {

        double vx_element = 0.0, vy_element = 0.0, vz_element = 0.0;
        int n0 = (*var.connectivity)[e][0];
        int n1 = (*var.connectivity)[e][1];
        int n2 = (*var.connectivity)[e][2];

        // Mean of the element's nodal velocities
        ConstArrayIndirectAccessor v = vel_cfl->view_const((*var.connectivity)[e]);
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

        // dt_maxwell.
        // For Maxwell-type rheologies with shearm < 1e11 Pa, use the same
        // visc_cut-reduced effective shear modulus as maxwell() in rheology.cxx,
        // so that tmp = rmu_eff*dt/(2*visc_min) remains bounded by fracm/2 = 0.25.
        double shearm = var.mat->shearm(e);
        bool is_viscoelastic = (param.mat.rheol_type & MatProps::rh_viscous) &&
                               (param.mat.rheol_type & MatProps::rh_elastic);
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
        if (is_viscoelastic && shearm < 1e11) {
            double v_min = var.mat->visc_min;
            double rmu   = (v_min < var.mat->visc_cut)
                           ? shearm * (v_min / var.mat->visc_cut)
                           : shearm;
            dt_maxwell = std::min(dt_maxwell, 0.5 * v_min / (1e-40 + rmu));
        } else {
            dt_maxwell = std::min(dt_maxwell, 0.5 * var.mat->visc_min / (1e-40 + shearm));
        }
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
                0.5 * minh * minh / (var.mat->therm_diff_max * var.mat->conductivity_shape_at(e).bound));
        
        const bool hydraulic = param.control.has_hydraulic_diffusion && hydraulic_element(*var.mat, e);
        const double inverse_biot = hydraulic ? hydraulic_inverse_biot_modulus(*var.mat, e, var.mat->phi0(e)) : 0;
        const double diffusivity = hydraulic
            ? var.mat->permeability_shape_at(e).bound * hydraulic_mobility(*var.mat, e) /
              hydraulic_storage(param, *var.mat, e, inverse_biot) : 0;
        hydro_diffusivity = std::max(hydro_diffusivity, diffusivity);

        // The drained modulus: the undrained K_u that compute_mass may use only adds mass.
        if (viscous_only) {
            const double h2_eta = minh * minh / var.mat->visc(e);
            visc_mod_h2 = std::min(visc_mod_h2,
                                   (var.mat->bulkm(e) + shear_share * var.mat->shearm(e)) * h2_eta);
            visc_h2 = std::min(visc_h2, h2_eta);
        }

        // dt_cf: explicit stability limit of the pf diffusion in evolve_pore_pressure,
        // dPf/dt = -div(q)/S_f + ..., D_h = (k/eta_f)/S_f, Forward Euler: dt <= 0.5*h^2/D_h. S_f
        // is the storage of the scheme's own fluid row: the pair runs at the constant-strain
        // S_pair (dvol is frozen through the subcycle), legacy mode at S_sigma. Only k > 0
        // elements constrain dt.
        if (param.control.is_compaction_flow()) {
            const double phi = (*var.porosity)[e];
            const double k   = cf_permeability(phi, cf_perm0(param), cf_n_perm(param),
                                                cf_phi_c_eff(cf_phi_c(param),
                                                              param.mat.percolation_threshold_damaged,
                                                              (*var.cf_damage)[e]));
            if (k > 0.0) {
                // Each storage must equal the one evolve_pore_pressure divides by, or the
                // subcycle count under-resolves the true D_h.
                double S_f;
                if (param.control.compaction_yp_pair) {
                    S_f = cf_storage_pair(std::max(phi, phi_st), cf_beta_f(param),
                                           var.mat->alpha_biot(e),
                                           var.mat->beta_mineral(e));
                    // Fixed-stress form (control.compaction_pair_fs_form): divq divides by
                    // S_pair + a in the kernel, a = (1 + r_b/g)/K >= 1/K -- bound with
                    // the CONSERVATIVE a = alpha^2/K (r_b = 0), the smallest stabilized
                    // storage any element sees. Change it with the kernel row.
                    if (param.control.compaction_pair_fs_form)
                        S_f += var.mat->alpha_biot(e) * var.mat->alpha_biot(e)
                               / var.mat->bulkm(e);
                    // No legacy-storage under-bound for the band: input.cxx rejects compaction-flow with
                    // biot_coeff != 1, where S_legacy = S_pair + 1/K > S_pair.
                } else {
                    // Fixed-stress split (control.compaction_fixed_stress): the stabilized storage
                    // (cf_storage_fixed_stress) replaces S_sigma. The pair never arms it.
                    S_f = (param.control.compaction_fixed_stress > 0.0)
                        ? cf_storage_fixed_stress(phi, cf_beta_f(param),
                                                   var.mat->alpha_biot(e),
                                                   var.mat->beta_mineral(e),
                                                   var.mat->bulkm(e),
                                                   param.control.compaction_fixed_stress)
                        : cf_storage_legacy(phi, cf_beta_f(param),
                                             var.mat->alpha_biot(e),
                                             var.mat->bulkm(e));
                }
                const double D_h = (k / cf_eta_f(param)) / S_f;
                // control.compaction_cfl_factor scales only the Picard substep bound; the unscaled one feeds
                // the global ceiling and the Anderson path's mixing.
                if (D_h > 0.0) {
                    dt_cf = std::min(dt_cf, cfl_f * 0.5 * minh * minh / D_h);
                    dt_cf_diff = std::min(dt_cf_diff, 0.5 * minh * minh / D_h);
                }
            }

            // The two limiters below are OUTSIDE the k > 0 test on purpose: they bound the
            // porosity RATE and the melt-borne heat Courant number, both of which read the
            // lagged div(q) / darcy_flux, not k. A sub-threshold element (k = 0 below its
            // cf_phi_c_eff threshold) still RECEIVES melt, so it still needs both bounds --
            // and it is exactly the element the one-way gate forces to accumulate.

            // Porosity-rate limit (control.compaction_dphi_frac > 0; the YPW-code rule
            // dt = frac*phi0/max|dphi/dt| with Dphi/Dt = -div q here).
            // Folded into dt_cf, NOT the global dt: the porosity transport runs once per
            // pf subcycle, so the auto subcycle count enforces the per-substep cap. div q
            // is the previous compaction-flow pass's value (compute_dt runs before the compaction-flow block) --
            // a one-step lag, same as every other state this limiter reads.
            if (param.control.compaction_dphi_frac > 0.0) {
                // C3 v3: the dilatancy demand rate is a porosity rate too -- same YPW
                // cap, so the per-substep in-pair increment K*B/(1+r_b) stays a small
                // fraction of the pair scale. One-step lag (last step's yield), like
                // divq; identically zero when dilatancy_porosity_coeff = 0 (bit-exact off).
                double adphi = std::fabs((*var.divq)[e])
                             + (*var.cf_dphi_pl_rate)[e];
                // The prescribed conversion source is a porosity rate as well. The field
                // is analytic (no divq-style one-step spatial lag), but the TIME gate
                // shares the limiter's cadence lag: compute_dt runs every
                // slow_updates_interval steps at the previous step's var.time, so a
                // gaussian_start_in_yr > 0 onset runs up to ~10 mechanical steps uncapped
                // (bounded by the phi clamps; input.cxx warns on delayed strong sources).
                // Zero when the source is off/outside its window.
                if (msrc.on) {
                    double r2 = 0.0;
                    #pragma acc loop seq
                    for (int d = 0; d < NDIMS; ++d) {
                        const double dx = (*var.coord_e)[e][d] - msrc.xc[d];
                        r2 += dx * dx;
                    }
                    adphi += std::fabs(cf_melt_src(msrc, r2));
                }
                const double dphi_cap = param.control.compaction_dphi_frac * param.ic.porosity_blob_background;
                if (adphi > 0.0)
                    dt_cf_rate = std::min(dt_cf_rate, dphi_cap / adphi);
                // Rock melting: evaluated fresh (its pressure is the step-top ref_pressure_e). The
                // step applies the frozen-rate increment A*(1 - exp(-dt/tau)), A = |rate|*tau, so
                // the cap is dt <= -tau*ln(1 - cap/A) and none when A <= cap; bounding the raw
                // rate instead sent dt_cf -> 0 as tau -> 0. Independent of the additive cap
                // above, so both saturated in one element admit up to 2*cap.
                if (param.control.has_rock_melting) {
                    double phi_eq, depl;
                    const double r = cf_rock_melt_rate(param, var, e, phi_eq, depl);
                    const double tau = r > 0.0 ? rm_tau_m : rm_tau_f;
                    const double A = std::fabs(r) * tau;
                    if (A > dphi_cap) {
                        const double dt_rm = -tau * std::log(1.0 - dphi_cap / A);
                        dt_cf_rate = std::min(dt_cf_rate, dt_rm);
                    }
                }
            }

            // compaction-flow thermal advection (doc/dev/compaction-flow-thermal.md): Courant
            // bound on the heat-capacity-weighted melt advection speed
            //   v_T = (rho_f*cp_f / rho_c_mix) * |q_e|.
            // Bounds the once-per-MECHANICAL-step temperature update, so it clamps
            // the GLOBAL dt (non-subcyclable, same class as dt_diffusion); a guard rail.
            // q_e = nodal-average darcy_flux (lagged one step, like divq above).
            // Armed wherever the advection term is ASSEMBLED, which is under compaction flow
            // alone. With conduction off, dt_diffusion is DBL_MAX too, so this is the only
            // thermal dt limit the mode has.
            if (param.control.is_compaction_flow()) {
                double q2 = 0.0;
                #pragma acc loop seq
                for (int d = 0; d < NDIMS; ++d) {
                    double qd = 0.0;
                    for (int i = 0; i < NODES_PER_ELEM; ++i)
                        qd += (*var.darcy_flux)[(*var.connectivity)[e][i]][d];
                    qd /= NODES_PER_ELEM;
                    q2 += qd * qd;
                }
                const double v_T = cf_rho_f(param) * cf_cp_f(param)
                                 * std::sqrt(q2) / var.mat->rhocp_mix(e);
                if (v_T > 0.0)
                    dt_tadv = std::min(dt_tadv, 0.5 * minh / v_T);
            }

            // Poroelastic-coupling stability limit (INCREMENTAL rheologies only; the pure
            // viscous branch takes P_s from ref_pressure, so its stress never feeds pf).
            // The operator-split closes a once-per-MECHANICAL-step feedback loop:
            //   div(q) --(eigenstrain dv_fluid = -divq*dt, x K in the stress update)-->
            //   mean stress --(P_s -> pf_target, implicit relax r/(1+r))--> pf
            //   --(Darcy, ~k/(eta_f h^2) per Pa)--> div(q).
            // Per-step gain g = [K*k/(eta_f h^2)] * dt * min(1, dt/tau), tau = S_f*zeta.
            // With g > 1 the loop doubles-or-worse each step regardless of the pf-diffusion
            // CFL or subcycling (the eigenstrain is applied once per mechanical step) --
            // observed as ~50x/step divq growth on the maxwell De->0 cfg with the viscous-
            // penalty K = 1e13. Enforce g <= CF_PE_GAIN by clamping the GLOBAL dt (this
            // limit is NOT subcyclable, unlike dt_cf).
            // dt_cf_pe RETIRED (Tier-1 Stage 5): its arming condition
            // (!ps_from_ref && !yp_pair) became unreachable when ps_from_ref was
            // derived as !yp_pair (the 2026-07-29 knob retirement). The variable and
            // its printout slots are kept so the dt-limiter dump format (and its
            // parsers) stay stable; it is always DBL_MAX now.
        }
        minl = std::min(minl, minh);
        const double dry_density = var.mat->rho(e);
        const double inertial_modulus = mass_scaling_modulus(param, *var.mat, e);

        if (hydraulic && param.control.has_darcy_heat_advection) {
            double q[NDIMS], norm = 0;
            hydraulic_element_flux(param, var, e, q);
            for (int d = 0; d < NDIMS; ++d) norm += q[d]*q[d];
            const double speed = var.mat->rho_fluid_reference(e)*var.mat->cp_fluid(e)*
                std::sqrt(norm)/var.mat->vol_heat_capacity(e);
            if (speed > 0)
                dt_thermal_advection = std::min(dt_thermal_advection, 0.5*minh/speed);
        }

        if (hydraulic && hydraulic_explicit_coupling(param)) {
            double bulk, shear;
            var.mat->elastic_moduli(e,bulk,shear);
            double modulus = bulk + 4.0/3.0*shear;
#ifndef ACC
            if (uses_ti) modulus = ti_modulus;
#endif
            if (!drained_wave_limit) {
                const double alpha = var.mat->alpha_biot(e);
                modulus += alpha*alpha / hydraulic_wave_storage(var, e, inverse_biot);
            }
            // Use the same CFL safety factor (1/5) as global_dt_min below.
            if (!param.control.is_quasi_static) {
                // Pores at residual saturation give the lowest density, and the
                // saturated undrained modulus bounds a partly saturated one, so
                // this speed bounds that of every saturation.
                const double sat = var.mat->has_partial_saturation
                    ? element_residual_saturation(*var.mat, e) : 1;
                const double speed = std::sqrt(modulus / hydraulic_bulk_density(*var.mat, e, sat));
                dt_hydro_wave = std::min(dt_hydro_wave, minh / (5*speed));
            } else {
                // rho_fict = K/(S*v)^2. Divide this length by S*v after
                // reducing the global velocity, using the same GVS mass floor.
                hydro_wave_length = std::min(hydro_wave_length,
                    minh*std::sqrt(bulk/modulus)/5);
                if (param.control.use_global_velocity_scaling) {
                    const double density_floor = dry_density*bulk / inertial_modulus;
                    hydro_wave_floor = std::min(hydro_wave_floor,
                        minh*std::sqrt(density_floor/modulus)/5);
                }
            }
        }

        // Find global min delta t to meet CFL condition
#ifndef ACC
        if (uses_ti) {
            const double pseudo_speed = std::max(var.max_vbc_val, param.control.characteristic_speed)
                * param.control.inertial_scaling;
            const double speed = param.control.is_quasi_static
                ? pseudo_speed * std::sqrt(ti_modulus / var.mat->bulkm(e))
                : std::sqrt(ti_modulus / dry_density);
            global_dt_min = std::min(global_dt_min, minh / speed / 5.0);
        } else
#endif
            global_dt_min = std::min(
                global_dt_min,
                minh / std::sqrt(inertial_modulus / dry_density) / 5.0);
    }

    #pragma acc wait

#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        if (!fixed_step) {
            double limits[] = {minl, dt_maxwell, dt_rsf, dt_diffusion, global_dt_min,
                               dt_hydro_wave, hydro_wave_length, hydro_wave_floor, dt_thermal_advection,
                               visc_mod_h2, visc_h2};
            var.mpi->minimum(limits, std::size(limits));
            minl=limits[0]; dt_maxwell=limits[1]; dt_rsf=limits[2]; dt_diffusion=limits[3];
            global_dt_min=limits[4]; dt_hydro_wave=limits[5];
            hydro_wave_length=limits[6]; hydro_wave_floor=limits[7]; dt_thermal_advection=limits[8];
            visc_mod_h2=limits[9]; visc_h2=limits[10];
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

    double dt_advection = 0;
    double dt_elastic = 0;

    if (hydraulic_explicit_coupling(param) && param.control.is_quasi_static) {
        const double scale = param.control.inertial_scaling *
            (param.control.use_global_velocity_scaling ? global_max_vem : max_vbc_val);
        dt_hydro_wave = hydro_wave_length/scale;
        // max(min(a),min(b)) <= min(max(a,b)): conservative also for mixed
        // materials whose velocity ceiling is reached in different elements.
        if (param.control.use_global_velocity_scaling)
            dt_hydro_wave = std::max(dt_hydro_wave, hydro_wave_floor);
    }

    // max_vbc_val here includes the surface-process velocity (see above),
    // unlike the one compute_mass receives — see MassScaling in geometry.hpp.
    const MassScaling scaling = compute_mass_scaling(param, var.mat->visc_min,
                                                     max_vbc_val, var.max_global_vel_mag);

    // dt_elastic on the strain_inert path uses the velocity compute_mass_scaling floors (the
    // MassScaling CFL invariant); dt_advection keeps the true velocity.
    double vem_mass = global_max_vem;
    if (param.control.strain_inert > 0 && param.control.strain_inert_vbc_fallback > 0)
        vem_mass = std::max(vem_mass, param.control.strain_inert_vbc_fallback);

    // Calculate dt_advection and dt_elastic
    if (param.control.use_global_velocity_scaling)
    {
        dt_advection = 0.5 * minl / global_max_vem;
        dt_elastic = (param.control.is_quasi_static) ?
            0.5 * minl / scaling.speed_atp :
            0.5 * minl / std::sqrt(param.mat.bulk_modulus[0] / param.mat.rho0[0]);
        dt_elastic = std::max(dt_elastic, global_dt_min); // Ensure dt_elastic is not smaller than global_dt_min
    }
    else
    {
        dt_advection = 0.5 * minl / max_vbc_val;
        dt_elastic = (param.control.is_quasi_static) ?
            ((param.control.strain_inert > 0) ?
                0.5 * minl * param.control.strain_inert / vem_mass :
                0.5 * minl / scaling.speed_mass) :
            0.5 * minl / std::sqrt(param.mat.bulk_modulus[param.mat.mattype_ref] / param.mat.rho0[param.mat.mattype_ref]);
    }

    // Reynolds limiter — mirrors the min(rho, rho_cap) that
    // compute_mass applies, using the same pseudo speed: when the cap binds,
    // the mass is lighter than speed_mass implies, so dt must honor the
    // correspondingly faster pseudo wave speed. (dt uses the mattype_ref
    // moduli as a global bound; the mass uses per-element moduli.)
    if (scaling.rho_cap > 0) {
        int mref = param.mat.mattype_ref;
        double pwave_ref = param.mat.bulk_modulus[mref] + 4.0/3.0 * param.mat.shear_modulus[mref];
        // Frame cap (mat.frame_yield > 0, doc/dev/compaction-flow-yp-pair.md): a HELD pair
        // element is elastic-UNDRAINED (K_u = K + 1/S_pair, no viscous drain to damp it) and its
        // pseudo-mass is xReyn-capped (compute_mass), so its pseudo wave speed is
        // sqrt(pwave_u/rho_cap), not the drained mirror below. On frame-ARMED elements the
        // mirror reads the same K_u compute_mass builds; every other element keeps the drained
        // reference (bit-exact for runs without a frame yield). Measurements: PRD 8b.
        double pwave_mirror = pwave_ref;
        if (param.control.is_compaction_flow() &&
        param.control.compaction_yp_pair) {
            bool frame_armed = false;
            for (std::size_t m = 0; m < param.mat.frame_yield.size(); ++m)
                if (param.mat.frame_yield[m] > 0.0) frame_armed = true;
            if (frame_armed) {
                double pwave_u_max = 0.0;
                double phi_uf = cf_storage_phi_floor(param, CF_PHI_EPS);   // non-const: named in shared() (gcc-8)
                #pragma omp parallel for default(none) shared(var, param, phi_uf) reduction(max:pwave_u_max)
                for (int e = 0; e < var.nelem; ++e) {
                    if (var.mat->frame_yield(e) <= 0.0) continue;
                    const double phi_u = std::max((*var.porosity)[e], phi_uf);
                    const double k_u = var.mat->bulkm(e)
                                     + 1.0 / cf_storage_pair(phi_u, cf_beta_f(param),
                                                              var.mat->alpha_biot(e),
                                                              var.mat->beta_mineral(e));
                    pwave_u_max = std::max(pwave_u_max, k_u + 4.0/3.0 * var.mat->shearm(e));
                }
                pwave_mirror = std::max(pwave_mirror, pwave_u_max);
            }
        }
        double rho_inert  = pwave_mirror / (scaling.speed_mass * scaling.speed_mass);
        if (rho_inert > scaling.rho_cap) {
            double vel_sound2 = std::sqrt(pwave_mirror / scaling.rho_cap);
            dt_elastic = std::min(dt_elastic, 0.5 * minl / vel_sound2);
        }
    }

#ifndef ACC
    if (uses_ti)
        dt_elastic = std::min(dt_elastic, global_dt_min);
#endif
    // control.dt_collapse_factor (analysis examples/294): measured against the previous output interval's
    // minimum, so a run's own gradual change never trips it; dt_elastic <= 0 is left to the dt <= 0 dump.
    if (param.control.dt_collapse_factor > 0 && param.control.is_quasi_static &&
        param.control.strain_inert > 0 && !param.control.use_global_velocity_scaling) {
        if (dt_elastic > 0 && dt_elastic * param.control.dt_collapse_factor < var.dt_elastic_ref)
            die_dt_collapse(param, var, *vel_cfl, dt_elastic, minl);
        var.dt_elastic_win_min = std::min(var.dt_elastic_win_min, dt_elastic);
    }

    // Combine dt calculations and incorporate the hydraulic limits + dt_cf.
    // compaction-flow subcycling (control.compaction_substep_max): the pf/porosity system subcycles at dt/nsub inside one
    // mechanical step (dynearthsol.cxx), so the pf CFL need not clamp the GLOBAL dt.
    //   0 (uncapped auto): dt_cf drops out of the global min entirely -- dt is set by the other
    //     limiters and the subcycle count adapts each step to the ratio nsub = ceil(dt/(0.9*dt_cf)).
    //   1 (legacy): dt_cf_ceil clamps the global dt, no subcycling.
    //   >1 (capped auto, the default): dt may grow only up to compaction_substep_max*dt_cf_ceil, keeping
    //     nsub <= compaction_substep_max with each substep <= dt_cf (= dt_cf_ceil at the default factor).
    // The raw per-substep limit is kept in var.dt_cf to size the subcycle count; the global
    // ceiling is built from dt_cf_ceil, so control.compaction_cfl_factor never lengthens the step. Under
    // control.compaction_pressure_solver = anderson the substep unit is the Anderson bound (no diffusion limit).
    dt_cf = std::min(dt_cf, dt_cf_rate);
    var.dt_cf = dt_cf;
    var.dt_cf_diff = dt_cf_diff;
    var.dt_cf_rate = dt_cf_rate;
    const double dt_cf_ceil = (param.control.compaction_pressure_solver == cf_pf_anderson)
                             ? cf_aa_dt_limit(param, dt_cf_diff, dt_cf_rate)
                             : std::min(dt_cf_diff, dt_cf_rate);
    double dt_cf_eff = dt_cf_ceil;
    if (param.control.compaction_substep_max == 0)
        dt_cf_eff = std::numeric_limits<double>::max();
    else if (param.control.compaction_substep_max > 1 && dt_cf_ceil < std::numeric_limits<double>::max())
        dt_cf_eff = dt_cf_ceil * param.control.compaction_substep_max;
    // dt_viscous: the explicit limit of 2*eta*edot on the pseudo-mass (rho as compute_mass builds it,
    // h = MIN ALTITUDE). It gives amplify*dt*lambda = (lambda*h^2/nu) / (2*NDIMS) against the
    // instability at 2; control.dt_fraction < 1 widens the margin. amplify = the damping gain on an
    // opposing force (fields.cxx apply_damping).
    // DEV(provisional, 2026-10-02): lambda*h^2/nu ~ 2.6-7.8 (2D product 1.95 at the top: a thin
    //   margin) rests on unrecorded DES meshes (doc/dev/compaction-flow.md, dt-viscous-margin).
    double dt_viscous = std::numeric_limits<double>::max();
    if (viscous_only) {
        double rho_h2_eta = visc_mod_h2 / (scaling.speed_mass * scaling.speed_mass);
        if (scaling.rho_cap > 0) rho_h2_eta = std::min(rho_h2_eta, scaling.rho_cap * visc_h2);
        const int opt = param.control.damping_option;
        const double d = param.control.damping_factor;
        const double amplify = (opt == 1 || opt == 4) ? 1 + d : (opt == 3) ? 2 - d : 1;
        dt_viscous = rho_h2_eta / (2 * NDIMS * amplify);
    }
    // The step is the smallest of the limits, times dt_fraction.
    const double dt_hydro_diffusion = hydro_diffusivity > 0
        ? 0.5 * minl * minl / hydro_diffusivity : std::numeric_limits<double>::max();
    const double dt_hydro_global = hydro_diffusivity > 0
        ? dt_hydro_diffusion * param.control.hydraulic_dt_multiplier : dt_hydro_diffusion;
    double dt = std::min({dt_elastic, dt_maxwell, dt_rsf, dt_advection,
                          dt_diffusion, dt_hydro_global, dt_hydro_wave, dt_thermal_advection, dt_cf_eff, dt_tadv,
                          dt_viscous}) *
                param.control.dt_fraction;
    if (param.debug.dt && mpi_reports(var)) {
        std::cout << "step #" << var.steps << "  dt: " << dt_maxwell << " "
                  << dt_rsf << " " << dt_diffusion << " "
                  << dt_hydro_global << " " << dt_cf << " " << dt_pe_retired << " " << dt_advection << " " << dt_elastic << " " << dt_tadv
                  << " sec, hydraulic wave limit = " << dt_hydro_wave << " sec\n";
    }
    if (dt <= 0) {
        if (mpi_reports(var))
            std::cerr << "Error: dt <= 0!  " << dt_maxwell << " " << dt_rsf
                      << " " << dt_diffusion
                      << " " << dt_hydro_global << " " << dt_cf << " " << dt_pe_retired << " " << dt_advection << " " << dt_elastic << " " << dt_tadv
                      << ", hydraulic wave limit = " << dt_hydro_wave << " sec\n";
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
    // volume_n is (node-averaged volume * NODES_PER_ELEM)
    // volume_n.assign(volume_n.size(), 0);
    // mass.assign(mass.size(), 0);
    // tmass.assign(tmass.size(), 0);

    // Shared pseudo-mass scaling policy (see MassScaling in geometry.hpp).
    // max_vbc_val here is the caller's var.max_vbc_val, without the
    // surface-process term compute_dt folds into its own scale.
    const MassScaling scaling = compute_mass_scaling(param, var.mat->visc_min,
                                                     max_vbc_val, var.max_global_vel_mag);
    const double pseudo_speed = scaling.speed_mass;
    const double pseudo_speed_ATP = scaling.speed_atp; // for ATP using global max velocity
    const double rho_cap = scaling.rho_cap;

    const bool hydraulic = rebuild_hydraulics && param.control.has_hydraulic_diffusion;
    if (hydraulic) var.mat->hydro_step_limit = 0;
    var.mat->thermal_step_limit = 0;
    constexpr int hydraulic_mass_slot = 4, hydraulic_check_slot = 5;

    double phi_st = cf_storage_phi_floor(param, CF_PHI_EPS);   // non-const: named in shared() (gcc-8)
#ifndef ACC
#ifdef GPP1X
    #pragma omp parallel default(none) shared(var, param, volume_n, mass, tmass, hmass, ymass, pseudo_speed, pseudo_speed_ATP, rho_cap, tmp_result, phi_st) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,hydraulic)
#else
    #pragma omp parallel default(none) shared(var, param, volume_n, mass, tmass, hmass, ymass, tmp_result, phi_st) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,hydraulic)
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

            // Undrained split (control.compaction_undrained): the pf co-update stiffens the volumetric
            // response to the UNDRAINED modulus K_u = K + M (M = 1/S_f, Biot modulus), so the
            // quasi-static pseudo-mass must be built from K_u (FLAC's apparent-modulus rule,
            // Itasca FLAC3D theory docs, fluid-mechanical interaction) or
            // the explicit mechanics loses its CFL margin exactly where the coupling is strong.
            // Only the inertial pseudo-density below uses K_u; the thermal/hydraulic/Young
            // masses keep the drained K.
            double bulkm_u = bulk;
            if (param.control.is_compaction_flow()) {
                if (param.control.compaction_yp_pair) {
                    // Pair mode responds UNDRAINED within a mechanical step: the fluid row
                    // returns pf_new = pf0 - (dt*divq + dvol)/S_pair exactly (run-2 review
                    // section 5, branch-independent), so where drainage is slow the momentum
                    // loop integrates K_u = K + 1/S_pair -- up to ~40x K on the acceptance
                    // cfgs, and growing as phi localizes downward (run-2 R2-4). phi is read
                    // at mass-build time (stale between remeshes like every mass input).
                    // RUN-3 MEASUREMENT: on all shipped pair cfgs the xReyn cap ALREADY
                    // binds 72-135x at the DRAINED modulus at step 0, so min(rho, rho_cap)
                    // = rho_cap before and after this augmentation -- the K_u mass is
                    // CAPPED-INERT there (E3's null explained); it acts only where the cap
                    // is off or slack. The xReyn rho-cap below bounds the MASS on the
                    // phi -> 0 tail, but
                    // where it binds the local pseudo wave speed exceeds what compute_dt's
                    // Reynolds mirror assumes (that mirror reads the DRAINED mattype_ref
                    // pwave): capped pair elements carry a CFL excess of
                    // sqrt(pwave_u/pwave_ref), ~3-5x at production phi and larger toward
                    // the floor -- a KNOWN OPEN HAZARD (run-2 reviewer MAJOR, recorded in
                    // the run-2 fix plan), not a safety guarantee. Extending the
                    // mirror per-element is the structural fix; it changes every capped
                    // pair run's dt and is deferred with its arithmetic.
                    const double phi_u = std::max((*var.porosity)[e], phi_st);
                    bulkm_u += 1.0 / cf_storage_pair(phi_u, cf_beta_f(param),
                                                      (*var.mat).alpha_biot(e),
                                                      (*var.mat).beta_mineral(e));
                } else if (param.control.compaction_undrained) {
                    // Tier-2 T2X-10: the PHYSICAL Biot modulus M = 1/(constant-strain
                    // storage), matching apply_undrained_split's M_e exactly (raw phi,
                    // same floor) -- the old cf_storage_legacy read undersized K_u to
                    // ~2K where the physical value is ~K + 1/(phi*beta_f).
                    const double phi_u = std::max((*var.porosity)[e], phi_st);
                    bulkm_u += 1.0 / cf_storage_pair(phi_u, cf_beta_f(param),
                                                      (*var.mat).alpha_biot(e),
                                                      (*var.mat).beta_mineral(e));
                }
            }

            if (param.control.is_quasi_static) {
                if (param.control.use_global_velocity_scaling) {
                    const double speed = std::min(pseudo_speed_ATP,
                                                  std::sqrt(mass_scaling_modulus(param, *var.mat, e) / var.mat->rho(e)));
                    rho = bulkm_u / (speed * speed);
                } else {
                    // strain-based scaling (strain_inert > 0): the P-wave modulus K + 4G/3
                    const double modulus = param.control.strain_inert > 0
                        ? bulkm_u + 4.0/3.0 * shear : bulkm_u;
                    rho = modulus / (pseudo_speed * pseudo_speed);
                    // Reynolds limiter: cap rho_inert so Re <= xReyn (shared with compute_dt)
                    if (rho_cap > 0) rho = std::min(rho, rho_cap);
                }
            } else if (param.control.has_hydraulic_diffusion) {
                // The density gravity loads: pores filled to the element saturation.
                rho = var.mat->has_partial_saturation ? partial_bulk_density(var, e)
                                                      : hydraulic_bulk_density(*var.mat, e);
            } else {
                rho = var.mat->rho_eff(e);  // true (effective) density for dynamic sim
            }

            double m = rho * (*var.volume)[e] / NODES_PER_ELEM;
            // Also under compaction-flow alone: melt-borne advection runs with has_thermal_diffusion off
            // and divides by tmass, so it must exist there too.
            const double tm = (has_temperature_transport(param) ||
                               param.control.is_compaction_flow())
                ? var.mat->rhocp_mix(e) * (*var.volume)[e] / NODES_PER_ELEM : 0.0;
            if (hydraulic) {
                if (hydraulic_element(*var.mat, e)) {
                    const double storage = hydraulic_storage(param, *var.mat, e);
                    const double diffusivity = hydraulic_mobility(*var.mat, e) / storage;
                    tr[hydraulic_mass_slot] = storage * (*var.volume)[e] / NODES_PER_ELEM;
                    tr[hydraulic_check_slot] = !(storage > 0 && std::isfinite(storage)) ||
                                              !std::isfinite(diffusivity) || diffusivity < 0 ||
                                              (var.pore_strain && !biot_porosity_valid(*var.mat,e,var.mat->phi(e))) ||
                                              (var.plastic_porosity && !((*var.plastic_porosity)[e] >= 0 &&
                                                                        (*var.plastic_porosity)[e] < 1));
                } else {
                    tr[hydraulic_mass_slot] = 0;
                    tr[hydraulic_check_slot] = 0;
                }
            }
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
                    if (has_temperature_transport(param) ||
                        param.control.is_compaction_flow())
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


namespace { namespace overlap {

#ifdef THREED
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

static Real evaluate(const Plane &plane, const Point &x)
{
    Real value = plane[0];
    for (int d = 0; d < NDIMS; ++d) value += plane[d+1]*x[d];
    return value;
}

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

static void integrate(const Simplex &piece, const Shape &old, const Shape &current,
                      Real scale_volume, bool integrate_shape_products, bool integrate_first_moments,
                      SimplexOverlap &result)
{
    const Real v = volume(piece)*scale_volume;
    result.volume += v;
    if (v == 0 || (!integrate_shape_products && !integrate_first_moments)) return;
    Real a[N][N], b[N][N], suma[N]={}, sumb[N]={};
    for (int k = 0; k < N; ++k)
        for (int j = 0; j < N; ++j) {
            a[k][j]=old.at(j,piece[k]); b[k][j]=current.at(j,piece[k]);
            suma[j]+=a[k][j]; sumb[j]+=b[k][j];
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
            for (int k = 0; k < N; ++k) value += a[k][j]*b[k][i];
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
                           int plane_count, Real scale, bool integrate_shape_products,
                           bool integrate_first_moments)
{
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
                ordered[k] = {std::atan2(dot(v,delta),dot(u,delta)), point};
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
    const Real scale_volume = scale*scale*scale;
    for (int f = 0; f < poly->count; ++f) {
        const Face &face = poly->face[f];
        Point midpoint{};
        for (int j = 0; j < face.count; ++j)
            for (int d = 0; d < NDIMS; ++d) midpoint[d] += face.vertex[j][d]/face.count;
        for (int j = 0; j < face.count; ++j) {
            const Simplex piece = {center,midpoint,face.vertex[j],face.vertex[(j+1)%face.count]};
            integrate(piece,old_shape,current_shape,scale_volume,integrate_shape_products,
                      integrate_first_moments,result);
        }
    }
    return result;
}
#endif

// The overlap of the source simplex with the target simplex and the half-spaces, in the
// frame of the source simplex.
static SimplexOverlap intersect(ConstArrayIndirectAccessor source, ConstArrayIndirectAccessor target,
                                const Bounds &source_bounds, const Bounds &target_bounds,
                                const HalfSpace *half_spaces, int half_space_count,
                                bool integrate_shape_products, bool integrate_first_moments)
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
    Simplex old, current;
    for (int j = 0; j < N; ++j)
        for (int d = 0; d < NDIMS; ++d) {
            old[j][d]=(Real(source[j][d])-source[0][d])/scale;
            current[j][d]=(Real(target[j][d])-source[0][d])/scale;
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
    Plane planes[MAX_PLANE];
    Real tolerance[MAX_PLANE];
    int plane_count = 0;
    for (int p = 0; p < N; ++p, ++plane_count)
        std::copy_n(current_shape.coefficient[p], N, planes[plane_count].begin());
    for (int h = 0; h < half_space_count; ++h, ++plane_count)
        planes[plane_count] = scaled_plane(half_spaces[h], source, scale);
    for (int p = 0; p < plane_count; ++p) {
        tolerance[p] = eps;
        for (int d = 0; d < NDIMS; ++d)
            tolerance[p] += margin[d]*std::fabs(planes[p][d+1]);
    }
    return clip(old,old_shape,current_shape,planes,tolerance,plane_count,scale,integrate_shape_products,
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
        if (p >= N) plane = scaled_plane(half_spaces[p - N], source, scale);
        const auto side = [&](const Point &q) {
            if (p >= N) return evaluate(plane,q);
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
        integrate(piece, old_shape, current_shape, scale * scale, integrate_shape_products,
                  integrate_first_moments, result);
    }
    return result;
#endif
}

} } // namespace overlap

SimplexOverlap simplex_overlap(ConstArrayIndirectAccessor old_coordinate,
                               ConstArrayIndirectAccessor new_coordinate,
                               bool integrate_shape_products, bool integrate_first_moments)
{
    const auto old_bounds = overlap::simplex_bounds(old_coordinate);
    const auto new_bounds = overlap::simplex_bounds(new_coordinate);
    if (overlap::disjoint(old_bounds, new_bounds)) return {};
    return overlap::intersect(old_coordinate, new_coordinate, old_bounds, new_bounds, nullptr, 0,
                              integrate_shape_products, integrate_first_moments);
}

double clipped_simplex_volume(ConstArrayIndirectAccessor old_coordinate,
                              ConstArrayIndirectAccessor new_coordinate,
                              const HalfSpace *half_spaces, int count, double *donor_moment)
{
    if (count > MAX_OVERLAP_HALF_SPACES)
        die(EXIT_INTERNAL_ASSERT, "Too many half-spaces for a simplex overlap.");
    const auto old_bounds = overlap::simplex_bounds(old_coordinate);
    const auto new_bounds = overlap::simplex_bounds(new_coordinate);
    const SimplexOverlap result = overlap::disjoint(old_bounds, new_bounds) ? SimplexOverlap{} :
        overlap::intersect(old_coordinate, new_coordinate, old_bounds, new_bounds, half_spaces, count,
                           false, donor_moment != nullptr);
    if (donor_moment)
        std::copy_n(result.donor_moment, NODES_PER_ELEM, donor_moment);
    return result.volume;
}

void corner_overlaps(ConstArrayIndirectAccessor donor, ConstArrayIndirectAccessor target,
                     double (&volume)[NODES_PER_ELEM][NODES_PER_ELEM])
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
            volume[i][j] = clipped_simplex_volume(donor,target,cuts,2*NDIMS);
        }
    }
}

void visit_cell_overlaps(const array_t &old_coordinate, const conn_t &old_connectivity,
                         const array_t &new_coordinate, const conn_t &new_connectivity,
                         bool integrate_shape_products, bool integrate_first_moments,
                         const std::function<void(int, const std::vector<CellOverlap> &, double)> &visit)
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
    using Candidate = nanoflann::ResultItem<std::uint32_t,double>;
    std::vector<Candidate> candidates, nearby;
    candidates.reserve(64);
    nearby.reserve(64);
    std::vector<CellOverlap> overlaps;
    for (int e = 0; e < static_cast<int>(new_connectivity.size()); ++e) {
        const auto coordinate = new_coordinate.view_const(new_connectivity[e]);
        const auto target_bounds = overlap::simplex_bounds(coordinate);
        double center[NDIMS];
        const double local_radius = enclose(coordinate,center);
        candidates.clear();
        for (const auto &entry : groups) {
            const DonorGroup &group = entry.second;
            const double reach = (group.radius+local_radius)*(1+1e-12);
            group.tree->radiusSearch(center,reach*reach,nearby,nanoflann::SearchParameters(0,false));
            for (const Candidate &item : nearby) {
                const int old = group.elements[item.first];
                const double bound = (radii[old]+local_radius)*(1+1e-12);
                if (item.second <= bound*bound && !overlap::disjoint(bounds[old], target_bounds))
                    candidates.emplace_back(old,item.second);
            }
        }
        std::sort(candidates.begin(),candidates.end(),[](const Candidate &a, const Candidate &b) {
            return a.second < b.second || (a.second == b.second && a.first < b.first);
        });

        overlaps.clear();
        double covered_volume = 0;
        for (const auto &candidate : candidates) {
            const int old = candidate.first;
            const auto intersection = overlap::intersect(old_coordinate.view_const(old_connectivity[old]),
                                                         coordinate, bounds[old], target_bounds, nullptr, 0,
                                                         integrate_shape_products, integrate_first_moments);
            if (intersection.volume > 0) {
                overlaps.push_back({old, intersection});
                covered_volume += intersection.volume;
            }
        }
        visit(e, overlaps, covered_volume);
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
