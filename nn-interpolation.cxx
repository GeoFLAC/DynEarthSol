#include "iostream"
#include <algorithm>
#include <memory>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "constants.hpp"
#include "parameters.hpp"
#include "barycentric-fn.hpp"
#include "mesh.hpp"
#include "utils.hpp"
#include "knn.hpp"
#include "markerset.hpp"
#include "nn-interpolation.hpp"
#include "remesh-scratch.hpp"


namespace {

    void find_nearest_neighbor(const Variables &var, KNN &kdtree,
                               int_vec &idx, int_vec &is_changed,
                               int_vec &idx_changed, int_vec &changed,
                               bool is_surface)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);

        double eps = 1e-15;
        int nqueries = is_surface ? var.bfacets[iboundz1]->size() : var.nelem;
        int ncomponents = is_surface ? NDIMS-1 : NDIMS;
        conn_t *connectivity = is_surface ? var.connectivity_surface : var.connectivity;

        array_t queries(nqueries);

        for (int d= 0; d < ncomponents; d++)
            average_nodal_to_elem(var.coord->component_const(d), *connectivity, nqueries, queries.component(d), is_surface);

        if (is_surface) queries.zero_component(NDIMS-1);

        #pragma acc wait

        {
            printf(is_surface ? "    Top surface:      "
                              : "    Element:          ");  fflush(stdout);
            kdtree.print_search("", nqueries, 1, nqueries);
            printf("\n");
        }

        neighbor* neighbors = kdtree.search(queries, nqueries, 1, false);

#ifndef ACC
        #pragma omp parallel for default(none) shared(neighbors,idx,is_changed,nqueries,eps)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector deviceptr(neighbors)
        for (int i=0; i<nqueries; i++) {
            idx[i] = int(neighbors[i].idx);
            is_changed[i] = (neighbors[i].dist2 < eps) ? 0 : 1;
        }

        int nchanged = 0;
        for (int i=0; i<nqueries; i++) {
            if (is_changed[i] > 0) {
                changed.push_back(i);
                idx_changed[i] = nchanged;
                nchanged++;
            }
        }

    }

    void find_acm_elem_ratios(const Variables &var,
                              const Barycentric_transformation &bary,
                              int_vec &is_changed,
                              KNN &kdtree,
                              int old_nelem,
                              nn_t &elems_vec,
                              ratio_t &ratios_vec,
                              double_vec &empty_vec,
                              int_vec &changed,
                              bool is_surface)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        const int neta0 = is_surface ? 20 : 10; // larger neta0, more accurate mapping
        const int neta1 = neta0 + 1; // different from neta0 to prevent the temporary point falling the edge of elements
        const int neta2 = neta0;
        const double spacing0 = 1.0 / neta0;
        const double spacing1 = 1.0 / neta1;
        const double spacing2 = 1.0 / neta2;

        const int max_el = std::min(32, old_nelem);
        const double eps = 1e-15;

        int nchanged = changed.size();

        elems_vec.resize(nchanged, -1);
        ratios_vec.resize(nchanged, false);
        empty_vec.resize(nchanged, 0);

        printf(is_surface ? "    Top surface ACM:  "
                          : "    Element ACM:      ");  fflush(stdout);

        if (!nchanged) {
            // no changed element, return directly
            printf("no changes\n");
            return;
        }

        double_vec2D sample_eta;
        if (is_surface) {
            for (int i=0; i<neta0; i++) {
#ifdef THREED
                for (int j=0; j<neta1; j++) {
                    double eta[3] = {(i + 0.5) * spacing0,
                                    (j + 0.5) * spacing1,
                                    1 - (i + 0.5) * spacing0 - (j + 0.5) * spacing1};
#else
                    double eta[2] = {(i + 0.5) * spacing0,
                                    1 - (i + 0.5) * spacing0};
#endif
                    if (eta[NODES_PER_FACET-1] < eps) continue;

                    sample_eta.push_back(double_vec(eta, eta + NODES_PER_FACET));
#ifdef THREED
                }
#endif
            }
        } else {
            for (int i=0; i<neta0; i++) {
                for (int j=0; j<neta1; j++) {
#ifdef THREED
                    for (int k=0; k<neta2; k++) {
                        double eta[4] = {(i + 0.5) * spacing0,
                                        (j + 0.5) * spacing1,
                                        (k + 0.5) * spacing2,
                                        1 - (i + 0.5) * spacing0 - (j + 0.5) * spacing1 - (k + 0.5) * spacing2};
#else
                        double eta[3] = {(i + 0.5) * spacing0,
                                        (j + 0.5) * spacing1,
                                        1 - (i + 0.5) * spacing0 - (j + 0.5) * spacing1};
#endif
                        if (eta[NODES_PER_ELEM-1] < eps) continue;

                        sample_eta.push_back(double_vec(eta, eta + NODES_PER_ELEM));
#ifdef THREED
                    }
#endif
                }
            }
        }
        int nsample = sample_eta.size();

        int queries_max = std::max(kdtree.max_batch_size(max_el), nsample);
        int elems_per_block_max = queries_max / nsample;

        int elems_per_block = std::min(elems_per_block_max, nchanged);
        int nblocks = (nchanged + elems_per_block - 1) / elems_per_block;

        {
            kdtree.print_search("", (long)nchanged * nsample, max_el, elems_per_block * nsample);

            if (nblocks > 1) {
                printf("/blk (%d x %sq|%se)", nblocks,
                        format_with_commas((unsigned long)elems_per_block * nsample).c_str(),
                        format_with_commas((unsigned long)elems_per_block).c_str());
                fflush(stdout);
            } else {
                printf(" (%s elem)\n", format_with_commas((unsigned long)nchanged).c_str());
            }
        }

        array_t queries(elems_per_block*nsample);

        conn_t *ptr_conn;
        int nnode_cell;
        if (is_surface) {
            ptr_conn = var.connectivity_surface;
            nnode_cell = NODES_PER_FACET;
        } else {
            ptr_conn = var.connectivity;
            nnode_cell = NODES_PER_ELEM;
        }

        for (int b=0; b<nblocks; b++) {
            int start = b * elems_per_block;
            int end = std::min((b + 1) * elems_per_block, nchanged);
            if (start >= end) continue;

            if (nblocks > 1) {printf(" %d", b+1); fflush(stdout);}

            queries.resize((end - start) * nsample);

#ifndef ACC
            #pragma omp parallel for default(none) shared(var, ptr_conn, nnode_cell, start, end, \
                sample_eta, nsample, queries, changed)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
            for (int i=start; i<end; i++) {
                int e = changed[i];
                int query_start = i - start;
                ConstArrayIndirectAccessor coord = var.coord->view_const((*ptr_conn)[e]);

                for (int j=0; j<nsample; j++) {
                    ArrayAccessor x = queries[query_start*nsample + j];
                    for (int d=0; d<NDIMS; d++) {
                        x[d] = 0;
                        for (int n=0; n<nnode_cell; n++)
                            x[d] += coord[n][d] * sample_eta[j][n];
                    }
                }
            }

            // find the nearest point nn in old_center
            neighbor* neighbors = kdtree.search(queries, (end-start)*nsample, max_el, false);

#ifndef ACC
            #pragma omp parallel for default(none) shared(var, bary, is_changed, \
                elems_vec, ratios_vec, empty_vec, sample_eta, \
                nsample, nchanged, changed, queries, neighbors, start, end) firstprivate(max_el)
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector deviceptr(neighbors)
            for (int i=start; i<end; i++) {
                int query_start = (i - start) * nsample;
                int e = changed[i];
                int elem_count_buf[32] = {0};
                int elem_keys[32] = {0};
                int elem_size = 0;
                // Samples inside the old mesh. It includes the samples in an old element past
                // the 32 slots of elems_vec, which are not stored but are not outside either.
                int ninside = 0;
                /* Procedure:
                *   1. Create a bunch of temporary points, uniformly distributed in the element.
                *   2. Locate these points on old elements.
                *   3. The percentage of points in each old elements is used as (approximate)
                *      volume weighting for the mapping.
                */
                for (int j=0; j<nsample; j++) {
                    // find the old element that is enclosing x
                    double r[NDIMS];
                    int old_e;
                    for (int jj=0; jj<max_el; jj++) {
                        old_e = neighbors[(query_start + j) * max_el + jj].idx;

                        if (old_e < 0) break; // occurs when cuda knn cannot find enough neighbors

                        bary.transform(queries[query_start + j], old_e, r);
                        if (bary.is_inside(r)) {
                            ++ninside;
                            bool found = false;
                            for (int ei = 0; ei < elem_size; ++ei) {
                                if (elem_keys[ei] == old_e) {
                                    elem_count_buf[ei]++;
                                    found = true;
                                    break;
                                }
                            }
                            if (!found && elem_size < 32) {
                                elem_keys[elem_size] = old_e;
                                elem_count_buf[elem_size] = 1;
                                elem_size++;
                            }
                            break;
                        }
                    }

                    /* not found, do nothing */
                    // std::cout << " not found\n";
                    continue;
                }

                // Count
                int total_count = 0;
                for (int k=0; k<elem_size; ++k)
                    total_count += elem_count_buf[k];

                // std::cout << "  has " << total_count << " points\n";

                // count ratio of new element volume outside the old boundary
                empty_vec[i] = double(nsample - ninside) / nsample;

                if (total_count == 0) {
                    // This happens when new material is added during remeshing,
                    // and this element is completely within the new material.
                    // Mark the element as unchanged instead to keep the result
                    // of nearest neighbor interpolation.
                    is_changed[e] = -1;
                    continue;
                }

                if (elem_size == 1) {
                    // This happens when the part of the new element inside the old mesh lies
                    // in one old element (any rest is new material outside the old mesh).
                    // Mark the element as unchanged instead to keep the result
                    // of nearest neighbor interpolation. The ancestor is recorded only for
                    // RemeshScratch::split_parent: inject_field skips is_changed <= 0.
                    elems_vec[i][0] = elem_keys[0];
                    ratios_vec[i][0] = 1.0;
                    is_changed[e] = -1;
                    continue;
                }

                const double inv = 1.0 / total_count;
                for (int k=0; k<elem_size; ++k) {
                    elems_vec[i][k] = elem_keys[k];
                    ratios_vec[i][k] = elem_count_buf[k] * inv;
                }
            }
        } // end of for (int b=0; b<nblocks; b++)

        #pragma acc wait
        
        if (nblocks > 1) printf("\n");

    }


    void prepare_interpolation(Variables &var,
                               const Barycentric_transformation &bary,
                               const array_t &old_coord,
                               const conn_t &old_connectivity,
                               int_vec &idx,
                               int_vec &is_changed,
                               int_vec &idx_changed,
                               nn_t &elems_vec,
                               ratio_t &ratios_vec,
                               double_vec &empty_vec,
                               bool is_surface)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);

        int_vec changed;
        int old_npoint = old_connectivity.size();

#ifdef NPROF_DETAIL
        nvtxRangePush("create kdtree for old elements");
#endif
        int ncomponents = is_surface ? NDIMS-1 : NDIMS;

        array_t points(old_npoint);

        for (int d= 0; d < ncomponents; d++)
            average_nodal_to_elem(old_coord.component_const(d), old_connectivity,
                                  old_npoint, points.component(d), is_surface);

        if (is_surface) points.zero_component(NDIMS-1);

        #pragma acc wait

#if defined(ACC) && !defined(USEMPI)
        array_t point_tmp(1);
        PointCloud cloud(point_tmp);
#else
        PointCloud cloud(points);
#endif

        NANOKDTree nano_kdtree(NDIMS, cloud);
        KNN kdtree(points, nano_kdtree);

#ifdef NPROF_DETAIL
        nvtxRangePop();
#endif

        find_nearest_neighbor(var, kdtree, idx, is_changed, idx_changed, changed, is_surface);

        find_acm_elem_ratios(var, bary, is_changed, kdtree, old_npoint, elems_vec, ratios_vec, empty_vec, changed, is_surface);

    }


    void boundary_field(const int_vec &is_changed,
                       const int_vec &idx_changed,
                       const double_vec &empty_vec,
                       double value, double_vec &target,
                       int ntarget)
    {
        double eps = 1e-15;

#ifndef ACC
        #pragma omp parallel for default(none) shared(target, is_changed, \
            idx_changed, empty_vec, value, ntarget, eps)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i=0; i<ntarget; i++) {
            if (is_changed[i] != 0) {
                int n = idx_changed[i];

                if (empty_vec[n] > eps)
                    target[i] = target[i] * (1.0 - empty_vec[n]) + value * empty_vec[n];
            }
        }
    }


    void boundary_field(const int_vec &is_changed,
                       const int_vec &idx_changed,
                       const double_vec &empty_vec,
                       double value, tensor_t &target,
                       int ntarget)
    {
        double eps = 1e-15;

#ifndef ACC
        #pragma omp parallel for default(none) shared(target, is_changed, \
            idx_changed, empty_vec, value, ntarget, eps)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i=0; i<ntarget; i++) {
            if (is_changed[i] != 0) {
                int n = idx_changed[i];

                if (empty_vec[n] > eps) {
                    for (int d=0; d<NSTR; d++)
                        target[i][d] = target[i][d] * (1.0 - empty_vec[n]) + value * empty_vec[n];
                }
            }
        }
    }


    void inject_field(const int_vec &idx,
                      const int_vec &is_changed,
                      const int_vec &idx_changed,
                      const nn_t &elems_vec,
                      const ratio_t &ratios_vec,
                      const double_vec &source,
                      double_vec &target,
                      int ntarget)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);

#ifndef ACC
        #pragma omp parallel default(none) shared(idx, source, \
            target, is_changed, idx_changed, ratios_vec, elems_vec, ntarget)
#endif
        {
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i=0; i<ntarget; i++) {
                int n = idx[i];
                target[i] = source[n];
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i=0; i<ntarget; i++) {
                if (is_changed[i]>0) {
                    int n = idx_changed[i];

                    target[i] = 0;
                    for (int j=0; j<32; j++) {
                        if (elems_vec[n][j] < 0) break;
                        target[i] += ratios_vec[n][j] * source[ elems_vec[n][j] ];
                    }
                }
            }
        }
    }


    void inject_field(const int_vec &idx,
                      const int_vec &is_changed,
                      const int_vec &idx_changed,
                      const nn_t &elems_vec,
                      const ratio_t &ratios_vec,
                      const tensor_t &source,
                      tensor_t &target,
                      int ntarget)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);

#ifndef ACC
        #pragma omp parallel default(none) shared(idx, source, \
            target, is_changed, idx_changed, elems_vec, ratios_vec, ntarget)
#endif
        {
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i=0; i<ntarget; i++) {
                int n = idx[i];
                for (int d=0; d<NSTR; d++) {
                    target[i][d] = source[n][d];
                }
            }

#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
            for (int i=0; i<ntarget; i++) {
                if (is_changed[i]>0) {
                    int n = idx_changed[i];

                for (int d=0; d<NSTR; d++) {
                    target[i][d] = 0;
                    for (int j=0; j<32; j++) {
                        if (elems_vec[n][j] < 0) break;
                        target[i][d] += ratios_vec[n][j] * source[ elems_vec[n][j] ][d];
                    }
                }
                }
            }
        }
    }


    void nn_interpolate_elem_fields(Variables &var, RemeshScratch &rs,
                                    const int_vec &idx,
                                    const int_vec &is_changed,
                                    const int_vec &idx_changed,
                                    const nn_t &elems_vec,
                                    const ratio_t &ratios_vec,
                                    const double_vec &empty_vec,
                                    bool is_surface = false)
    {
        PROFILE_RANGE_DETAIL(__FUNCTION__);
        if (is_surface) {
            const int nfacet = idx.size();

            double_vec *new_edvacc_surf = new double_vec(nfacet);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.surfinfo.edvacc_surf, *new_edvacc_surf, nfacet);
            double_vec *new_edvacc_extr = new double_vec(nfacet);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.surfinfo.edvacc_extr, *new_edvacc_extr, nfacet);

            #pragma acc wait

            delete var.surfinfo.edvacc_surf;
            var.surfinfo.edvacc_surf = new_edvacc_surf;
            delete var.surfinfo.edvacc_extr;
            var.surfinfo.edvacc_extr = new_edvacc_extr;
        } else {
            int e = var.nelem;   // named in shared(): non-const for gcc-8 (OpenMP 4.5)

            // pore_recovery is rebuilt from pore_dilation at the start of every
            // step (prepare_pore_recovery); reallocate_variables only resizes it.
            for (double_vec **history : {&var.pore_strain, &var.matrix_pressure,
                                        &var.pore_dilation, &var.pore_plastic_increment}) {
                if (!*history) continue;
                double_vec *mapped = new double_vec(e);
                inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, **history, *mapped, e);
                // Strain histories of material entering the mesh start at zero. Matrix
                // pressure is an absolute pressure: keep the mean of the old elements
                // the new one overlaps rather than drawing it towards 0 Pa.
                if (*history != var.matrix_pressure)
                    boundary_field(is_changed, idx_changed, empty_vec, 0.0, *mapped, e);
                #pragma acc wait
                delete *history;
                *history = mapped;
            }

            double_vec *new_plstrain = new double_vec(e);
            if (!rs.conservative_plstrain_remap)
                inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.plstrain, *new_plstrain, e);

            double_vec *new_delta_pls = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.delta_plstrain, *new_delta_pls, e);

            tensor_t *new_strain = new tensor_t(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.strain, *new_strain, e);

            // Blend interpolated strain with zero strain on the part of the cell
            // outside the old mesh.
            if (!rs.conservative_plstrain_remap)
                boundary_field(is_changed, idx_changed, empty_vec, 0.0, *new_plstrain, e);
            boundary_field(is_changed, idx_changed, empty_vec, 0.0, *new_delta_pls, e);
            boundary_field(is_changed, idx_changed, empty_vec, 0.0, *new_strain, e);

            #pragma acc wait

            double_vec *new_radiogenic_source = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.radiogenic_source, *new_radiogenic_source, e);

            double_vec *new_dyn_fric_coeff = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.dyn_fric_coeff, *new_dyn_fric_coeff, e);

            double_vec *new_state_variable = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.state_variable, *new_state_variable, e);

            double_vec *new_volume_old = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.volume_old, *new_volume_old, e);

            if (rs.conservative_plstrain_remap)
                rs.old_plstrain.reset(var.plstrain);
            else
                delete var.plstrain;
            var.plstrain = new_plstrain;

            delete var.delta_plstrain;
            var.delta_plstrain = new_delta_pls;

            delete var.strain;
            var.strain = new_strain;

            #pragma acc wait

            // NN-remap the element stress alongside the other element fields;
            // spr_node_to_elem still owns the final stress on the new mesh.
            // The conservative stress remap keeps this stress only where no old cell covers a new one.
            tensor_t *new_stress = new tensor_t(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.stress, *new_stress, e);

            double_vec *new_stressyy = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.stressyy, *new_stressyy, e);

            // Deborah-blend weight (computed on the old mesh in spr_elem_to_node):
            // ride it through the remesh so spr_node_to_elem can blend per new
            // element. Null when remesh() switched the SPR chain off.
            std::unique_ptr<double_vec> new_blend_w;
            if (rs.spr_blend_weight) {
                new_blend_w = std::make_unique<double_vec>(e);
                inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *rs.spr_blend_weight, *new_blend_w, e);
            }

            // Untouched-stress carry-through: ride the centering reference through
            // the remesh (verbatim for unchanged elements); is_changed here IS
            // rs.remesh_is_changed, which spr_node_to_elem consumes.
            auto new_p_ref_old = std::make_unique<double_vec>(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *rs.spr_p_ref_old, *new_p_ref_old, e);

            // needed by the heat sources in update_temperature
            double_vec *new_viscosity = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.viscosity, *new_viscosity, e);

            // A melt fraction only: ContentRemap::transfer projects a hydraulic porosity.
            double_vec *new_porosity = nullptr;
            if (rs.remap_porosity) {
                new_porosity = new double_vec(e);
                inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.porosity, *new_porosity, e);
                boundary_field(is_changed, idx_changed, empty_vec, 0.0, *new_porosity, e);
            }
            // Solidified-melt accumulator (rock melting): an intensive fraction, persistent state.
            double_vec *new_rock_solid_acc = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.rock_solid_acc, *new_rock_solid_acc, e);
            double_vec *new_compaction = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.compaction, *new_compaction, e);
            double_vec *new_divq = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.divq, *new_divq, e);
            // Remapped so that it is resized: update_temperature writes it for every element each
            // step. The values only fill the post-remesh frame; the next step overwrites them.
            double_vec *new_adv_heat = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec,
                         *var.cf_adv_heat_rate, *new_adv_heat, e);

            // fluid_pressure: NN-remapped like the stress, so untouched elements keep it verbatim and
            // spr_node_to_elem limits the SPR nodal average (a smoothing) to CHANGED ones.
            double_vec *new_fluid_pressure = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.fluid_pressure, *new_fluid_pressure, e);
            // Cavitation void porosity (mat.cavitation): persistent element state, carried
            // through like fluid_pressure (untouched elements verbatim).
            double_vec *new_phi_vap = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.cf_phi_vap, *new_phi_vap, e);
            // Plastic damage (mat.damage_strain_scale): carried and zeroed exactly like plstrain, so
            // D <= 1 - exp(-plstrain/eps_D) survives the remap (both maps are convex).
            double_vec *new_damage = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.cf_damage, *new_damage, e);
            boundary_field(is_changed, idx_changed, empty_vec, 0.0, *new_damage, e);
            // NMD sub-patch drift: derived from vol_ref every step; this remap only resizes it.
            // Keep it unconditional: it is the only resize.
            double_vec *new_vol_drift = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.vol_drift, *new_vol_drift, e);
            // The NMD V_ref, carried as the intensive ratio vol_ref/volume (remesh() converts it).
            // Unconditional: the only resize of vol_ref.
            double_vec *new_vol_ref = new double_vec(e);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, *var.vol_ref, *new_vol_ref, e);

            delete var.radiogenic_source;
            var.radiogenic_source = new_radiogenic_source;

            delete var.dyn_fric_coeff;
            var.dyn_fric_coeff = new_dyn_fric_coeff;

            delete var.state_variable;
            var.state_variable = new_state_variable;

            delete var.volume_old;
            var.volume_old = new_volume_old;

            #pragma acc wait

            if (rs.force_balanced_stress_remap) {
                rs.old_centered_stress.reset(var.stress);
                rs.old_centered_stressyy.reset(var.stressyy);
            } else {
                delete var.stress;
                delete var.stressyy;
            }
            var.stress = new_stress;
            var.stressyy = new_stressyy;

            rs.spr_blend_weight = std::move(new_blend_w);
            rs.spr_p_ref_old = std::move(new_p_ref_old);

            delete var.fluid_pressure;
            var.fluid_pressure = new_fluid_pressure;

            delete var.cf_phi_vap;
            var.cf_phi_vap = new_phi_vap;

            delete var.cf_damage;
            var.cf_damage = new_damage;

            delete var.vol_drift;
            var.vol_drift = new_vol_drift;

            delete var.vol_ref;
            var.vol_ref = new_vol_ref;

            // The averaged fields, as the fields above; the plastic rate, as the plastic
            // increment, is 0 outside the old mesh. The averaged strain rate keeps its copy
            // there, as the stress does: the live strain rate comes again from the velocity,
            // which no average can.
            if (rs.averages) {
                AveragedFields &a = *rs.averages;
                tensor_t new_strain_rate(e), new_avg_stress(e);
                double_vec new_plastic_rate(e);
                inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, a.strain_rate, new_strain_rate, e);
                inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, a.stress, new_avg_stress, e);
                inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec, a.plastic_strain_rate, new_plastic_rate, e);
                boundary_field(is_changed, idx_changed, empty_vec, 0.0, new_plastic_rate, e);
                #pragma acc wait
                a.strain_rate = std::move(new_strain_rate);
                a.stress = std::move(new_avg_stress);
                a.plastic_strain_rate.swap(new_plastic_rate);
            }

            #pragma acc wait

            delete var.viscosity;
            var.viscosity = new_viscosity;

            if (new_porosity) {
                delete var.porosity;
                var.porosity = new_porosity;
            }
            delete var.rock_solid_acc;
            var.rock_solid_acc = new_rock_solid_acc;
            delete var.compaction;
            var.compaction = new_compaction;
            delete var.divq;
            var.divq = new_divq;
            delete var.cf_adv_heat_rate;
            var.cf_adv_heat_rate = new_adv_heat;
        }

    }

} // anonymous namespace


void nearest_neighbor_interpolation(Variables &var,
                                    const Barycentric_transformation &bary,
                                    const array_t &old_coord,
                                    const conn_t &old_connectivity,
                                    RemeshScratch &rs,
                                    const bool is_surface)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    {
        int nqueries;

        if (is_surface) {
            nqueries = var.connectivity_surface->size();
        } else {
            nqueries = var.nelem;
        }

        int_vec idx(nqueries); // nearest element
        int_vec idx_changed(nqueries);

        // Is the element changed during remeshing? The element pass fills
        // rs.remesh_is_changed (allocated by remesh(), read by spr_node_to_elem
        // to keep the stress of unchanged elements verbatim); the surface pass
        // uses a local.
        int_vec is_changed_surf(is_surface ? nqueries : 0);
        int_vec &is_changed = is_surface ? is_changed_surf : *rs.remesh_is_changed;

        nn_t elems_vec;
        ratio_t ratios_vec;
        double_vec empty_vec; // radio between old element and boundary empty

        prepare_interpolation(var, bary, old_coord, old_connectivity, \
                idx, is_changed, idx_changed, elems_vec, ratios_vec, empty_vec, is_surface);

        // rs.split_parent, so the replenisher assigns a one-ancestor element its parent's
        // mattype instead of guessing from nearest markers across an interface.
        // var.elemmarkers and var.markers_in_elem still describe the OLD mesh here.
        if (!is_surface) {
            SplitParents &split = rs.split_parent;
            split.mat.assign(var.nelem, -1);
            split.time.assign(var.nelem, 0.);
            const MarkerSet &ms = *var.markersets[0];
            for (int e = 0; e < var.nelem; ++e) {
                int parent = -1;
                if (!is_changed[e]) {
                    parent = idx[e];
                } else {
                    const int row = idx_changed[e];
                    if (elems_vec[row][0] >= 0 && elems_vec[row][1] < 0)   // exactly 1 ancestor
                        parent = elems_vec[row][0];
                }
                if (parent < 0) continue;
                const int_vec &em = (*var.elemmarkers)[parent];
                int mt = -1, nnz = 0;
                for (int t = 0; t < (int)em.size(); ++t)
                    if (em[t] > 0) { ++nnz; mt = t; }
                if (nnz != 1) continue;
                split.mat[e] = mt;
                // nnz == 1: the parent holds at least one marker and all are mattype mt
                const int m0 = ms.lowest_index_marker((*var.markers_in_elem)[parent], mt);
                if (m0 < 0)
                    die(EXIT_INTERNAL_ASSERT, "nearest_neighbor_interpolation: elemmarkers counts "
                        "a marker that markers_in_elem lacks");
                split.time[e] = ms.get_time(m0);
            }
        }

        if (!is_surface && var.shear_heating_rate) {
            #pragma acc wait
            double_vec *power = new double_vec(var.nelem);
            inject_field(idx, is_changed, idx_changed, elems_vec, ratios_vec,
                         *var.shear_heating_rate, *power, var.nelem);
            #pragma acc wait
            delete var.shear_heating_rate;
            var.shear_heating_rate = power;
        }
        nn_interpolate_elem_fields(var, rs, idx, is_changed, idx_changed, elems_vec, ratios_vec, empty_vec, is_surface);
    }

}
