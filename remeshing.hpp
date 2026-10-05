#ifndef DYNEARTHSOL3D_REMESHING_HPP
#define DYNEARTHSOL3D_REMESHING_HPP

int bad_mesh_quality(const Param&, const Variables&, int&, double&);
// Metric-size remesh trigger (mesh.mmg_size_trigger_frac; return code 4 at the call sites):
// consult ONLY when bad_mesh_quality returned 0 -- correctness triggers always win. Mutates
// its own derived progress-guard state in var (never checkpointed).
bool metric_size_trigger(const Param&, Variables&);
// A remesh made headway on a violation set when it left at most this fraction of it: the metric-size
// trigger's progress guard and the initial melt refinement's pass test.
const double REMESH_PROGRESS_FRAC = 0.7;
// Melt-change remesh trigger (mesh.mmg_remesh_phi_trigger; return code 5), consulted after
// metric_size_trigger.
bool phi_change_trigger(const Param&, const Variables&);
// Elements R9 would split: the initial melt refinement's pass test.
int count_melt_oversized(const Param&, const Variables&);
// The melt-change trigger baseline var.phi_excess_remesh, taken at init and after every remesh.
void snapshot_melt_excess(const Param&, Variables&);
void remesh(const Param&, Variables&, int);
void validate_stress_remap_boundaries(const Param&, const Variables&);
void initialize_elem_size_n(const Variables&, double_vec &);
void detect_side_profile(const Param&, Variables&, uint side_bits);
double side_wall_top_z(const Variables&, int t);

// Along-strike coordinate of point x (indexed by axis) on restored side wall t: y on the x walls,
// x on the y walls. A 2D wall is a line: 0.
template <class X>
inline double side_wall_strike([[maybe_unused]] const X &x, [[maybe_unused]] int t)
{
#ifdef THREED
    return x[1 - SIDEWALL_AXIS[t]];
#else
    return 0.;
#endif
}

// SideProfile lookups at (s, rel): s along strike (side_wall_strike), rel below the column top
// (SideProfile). Both locate the point as side_profile_locate does and assert a recorded column.
// The recorded material of the profile element at (s, rel).
int side_profile_mattype_at(const SideProfile&, double s, double rel);
// Marks in in_win (nmat entries) every material the profile assigns at s within depths [lo, hi].
void side_profile_mattypes_within(const SideProfile&, double s, double lo, double hi,
                                  std::vector<char> &in_win);
// Builds the derived lookup index; call after a profile is recorded or read back.
void side_profile_index_elems(SideProfile&);

struct MMGInput;
struct MMGOutput;
// The floor of the size targets in the metric handed to MMG.
double mmg_metric_floor(const Mesh&);
// Element sizes and per-node plastic-strain size targets of any mesh (R5, the initial weak zone).
void plastic_size_targets(double coeff, const conn_t &connectivity, const double_vec &volume,
                          const double_vec &plstrain, const double_vec &init_size,
                          int nnode, int nelem, double_vec &esize, double_vec &target);
// R5's oversized test: an element at least twice its own size target.
inline bool r5_oversized(double esize, double target) { return esize >= 2.0 * target; }
// mmg_adapt under the post-output quality gate (FREEZE / REQUIRED POLICY), for remesh() and the
// initial refinements (mesh.cxx). req_node/req_elem must be the vectors in.required_node /
// required_elem point into (asserted); the gate edits them in place.
void mmg_adapt_quality_gated(const Param&, const MMGInput &in, MMGOutput &out,
                             std::vector<char> &req_node, std::vector<char> &req_elem);
#ifndef THREED
// Bisects the over-long required interface edges (iface) and their triangles before MMG; grows
// the arrays in place. Called by remesh() (pull_down) and refine_initial_side_walls.
void presubdivide_interface_edges(std::vector<double> &coord, std::vector<int> &conn,
                                  std::vector<double> &metric, std::vector<char> &reqn,
                                  std::vector<char> &reqe, std::vector<int> &iface,
                                  int &nn, int &ne, std::vector<int> *elem_ref, bool pull_down,
                                  bool verbose);
#endif


#include <vector>
// fixed[n*NDIMS+d] = 1 where apply_vbcs overwrites the component regardless of its value (the
// velocity-constrained DOFs). remesh() uses it to strip the wall reactions from the pre-remesh
// residual before it is interpolated.
void constrained_dof_mask(const Param &param, const Variables &var, std::vector<char> &fixed);

// Stress projection (compaction flow only): after the stress remap, add the elastic increment C:eps(u)
// (projection_bulkm) that returns the nodal force to r_target, the pre-remesh residual carried to
// the new mesh. Both residuals are the UNDAMPED force (FLAC damping is nonlinear in the force);
// var.force holds the force of the remapped stress on entry. See remesh_projection_supported.
void project_stress_to_equilibrium(const Param &param, Variables &var, const array_t &r_target);

#endif
