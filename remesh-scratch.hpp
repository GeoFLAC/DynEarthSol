#ifndef DYNEARTHSOL3D_REMESH_SCRATCH_HPP
#define DYNEARTHSOL3D_REMESH_SCRATCH_HPP

#include <memory>
#include <vector>

#include "parameters.hpp"

// Per NEW element: if its part inside the old mesh lies in exactly one old element whose markers
// are all one mattype, that mattype (mat), else -1; time: that old element's lowest-index marker's
// time. Filled by nearest_neighbor_interpolation, read by remap_markers' replenishment.
struct SplitParents {
    std::vector<int> mat;
    std::vector<double> time;
};

// What one remesh() passes between its steps and nothing outside it reads. remesh() owns it,
// so all of it is freed when the remesh returns.
struct RemeshScratch {
    // The stress-remap transients, on the heap: OpenACC kernels read and write them through
    // pointers, which reach managed memory but not the host stack. stress_n and spr_blend_weight
    // double as the switch for the SPR recovery: remesh() leaves them null when the rheology has
    // no viscous component, and each consumer skips its part of the chain on that.
    // - stress_n, stressyy_n: SPR-recovered nodal stress
    // - spr_blend_weight: Deborah weight toward the NN-remapped stress (1 = NN, 0 = SPR)
    // - spr_p_ref_old: the old mesh's reference pressure (SurfaceReference), per element
    // - remesh_is_changed: the NN pass's per-NEW-element is_changed mapping
    //   (0 = geometry identical to an old element, 1 = remapped, -1 = ACM failed)
    std::unique_ptr<tensor_t> stress_n;
    std::unique_ptr<double_vec> stressyy_n;
    std::unique_ptr<double_vec> spr_blend_weight;
    std::unique_ptr<double_vec> spr_p_ref_old;
    std::unique_ptr<int_vec> remesh_is_changed;

    // The averaged fields the frame after this remesh writes (Output's held averages), carried
    // to the new mesh as their live fields are; null if that frame holds none. avg_stress_n: the
    // SPR-recovered nodal averaged stress, null when stress_n is.
    AveragedFields *averages = nullptr;
    std::unique_ptr<tensor_t> avg_stress_n;

    // Keep the old field through NN interpolation when the overlap pass supplies plastic strain.
    bool conservative_plstrain_remap = false;
    std::unique_ptr<double_vec> old_plstrain;
    std::unique_ptr<double_vec> old_weak_plane_plstrain;   // with old_plstrain, the plane's share
    bool force_balanced_stress_remap = false;
    std::unique_ptr<tensor_t> old_centered_stress;
    std::unique_ptr<double_vec> old_centered_stressyy;
    std::unique_ptr<array_t> stress_remap_acceleration;
    double stress_remap_platen_acceleration = 0;

    // Per OLD node: 1 if this remesh moved (flatten_*), deleted or collapsed it
    // (detect_flatten_broken); read by barycentric_node_interpolation's "interior node not
    // found" warning.
    std::vector<char> affected_old_node;

    enum class BasalDonor : char { none, saturated, unsaturated };
    std::vector<BasalDonor> basal_donor;  // per old node on a porous bottom facet
    double_vec inlet_pressure;           // per NEW exterior node, closed against its receiving support

    // Per NEW node: 1 if barycentric_node_interpolation found it outside the old mesh and copied
    // the nearest old node's fields. restore_side_fields (option 13) and remesh() overwrite some
    // of those copies (see there); the rest stay.
    std::vector<char> node_outside;

    SplitParents split_parent;

    // Per material with a plane of weakness (has_weak_plane, else empty): per NEW element, the
    // orientation n n of the old elements of that dominant material, weighted as the other
    // fields are, and the weight of those old elements. Filled by nearest_neighbor_interpolation,
    // read by finish_weak_plane_normal once the new elements have their materials.
    std::vector<char> has_weak_plane;
    std::vector<std::unique_ptr<tensor_t>> weak_plane_orientation;
    std::vector<double_vec> weak_plane_weight;
    // The dominant material of each old element, and per material with a plane the centre and
    // the normal of each old element of that material, for a new element that none of them
    // overlaps. remesh() frees all of these once finish_weak_plane_normal() has run.
    int_vec weak_plane_old_material;
    std::vector<std::unique_ptr<array_t>> weak_plane_donor_center, weak_plane_donor_normal;
};

#endif
