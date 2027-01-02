#ifndef DYNEARTHSOL3D_BC_HPP
#define DYNEARTHSOL3D_BC_HPP

// OpenMP: a loop over fewer boundary nodes or elements than this runs on one thread, because
// starting and joining the threads costs more than the loop. From timings of the 2D surface step
// with 6 threads: 256 is slower than threading every loop at 150 top nodes with g++.
const int min_threaded_loop = 128;

bool is_on_boundary(const Variables &var, int node);
void convert_bc_codes(Param &p);
double find_max_vbc(const BC &bc);
void create_boundary_normals(const Param &param, const Variables &var, array_t &bnormals,
                             double_vec& edge_vec, int* edge_slot);
void create_boundary_edges(const Param &param, const Variables &var, double_vec& edge_vec,
                           int* edge_slot);
// The layout of the vbc_controls() record. A checkpoint without it, or with another layout,
// restarts by applying the conditions at every node. A new layout needs new dataset names:
// in a build with fieldcheck=1, check_restart() stops on a listed name that the restart did not read.
constexpr int vbc_controls_version = 1;
double_vec vbc_controls(const Param &param, const Variables &var);
double_vec legacy_vbc_controls(const Param &param, const Variables &var);
bool apply_changed_vbcs(const Param &param, const Variables &var, const double_vec &saved,
                        array_t &vel);
// Homogeneous/normalized modes are used to construct the corrected PT subspace.
// With the defaults the configured boundary velocities are applied.
void apply_vbcs(const Param &param, const Variables &var, array_t &vel,
                bool homogeneous = false, bool normalized = false);

struct VelocityConstraints {
    Array2D<double, NDIMS*NDIMS> projector;
    array_t prescribed;
    int_vec free_rank;
    explicit VelocityConstraints(int n) : projector(n), prescribed(n), free_rank(n) {}
};
void build_velocity_constraints(const Param& param, const Variables& var,
                                VelocityConstraints& constraints, bool homogeneous = false);
void validate_platen_constraints(const Param& param, const Variables& var);
void project_free_vectors(const Variables& var, const VelocityConstraints& constraints,
                          array_t& vectors, bool include_prescribed = false);
void apply_stress_bcs(const Param& param, const Variables& var, array_t& force,
                      double displacement_dt = 0);
void remove_slant_wall_normal_force(const Param& param, const Variables& var, array_t& force);
bool side_wall_vbc_is_inflow(const BC &bc, int t, double time_in_yr);
bool side_wall_vbc_is_outflow(const BC &bc, int t, double time_in_yr);
void apply_stress_bcs_neumann(const Param& param, const Variables& var, array_t& force);
// Rigid frictionless top platen (bc.vbc_z1 = 8): all top nodes share one
// vertical velocity and slide freely. The platen force is the total vertical
// force on the top nodes, shared in proportion to nodal mass.
// Intersecting supports must leave the top nodes' vertical motion free.
void apply_platen_velocity(const Param& param, const Variables& var, array_t& vel);
void apply_platen_force(const Param& param, const Variables& var, array_t& force);
// save_boundary_volumes(var, elems, n, *var.volume_old) goes before a boundary moves and
// restore_boundary_volumes after the correction of its elements, which reads the saved volumes
// (boundary_growth): correct_boundaries and the MPI surface steps. Both take the first n of elems.
// Not with finite-density surface diffusion, where volume already holds the volume before the move.
void save_boundary_volumes(const Variables& var, const int_vec& elems, int n, double_vec& volume);
void restore_boundary_volumes(const Variables& var, const int_vec& elems, int n, double_vec& volume);
void restore_surface_porosity(const Variables& var, const double_vec& surface_pores);
void correct_boundary_elements(const Param& param, const Variables& var, const int_vec& elems, double_vec& volume,
                               tensor_t& stress, tensor_t& strain, tensor_t& strain_rate, double_vec& plstrain,
                               double *pore_volume_fractions = nullptr);
// This step's change of each top node by the surface process (surfinfo.dh). Returns the time that
// the change covers (s): the step, or GoSPL's coupling interval, or 0 in a step without coupling.
double compute_surface_dh(const Param& param, const Variables& var);
#ifdef HAS_GOSPL_CPP_INTERFACE
// Whether compute_surface_dh() will read var.vel in this step: only for a coupling without a history of the surface.
bool gospl_reads_velocity(const Variables& var);
#endif
// Moves the top nodes by surfinfo.dh and accumulates what the marker correction reads.
void correct_boundary_nodes(const Variables& var, array_t& coord);
// surfinfo.max_surf_vel, which compute_dt reads: the largest surfinfo.dh over the time DH_TIME that
// it covers. The speed of GoSPL's last coupling interval holds while DH_TIME is 0.
void update_max_surface_speed(const Param& param, const Variables& var, double dh_time, SurfaceInfo& surfinfo);
// For a remesh, which clears surfinfo.dhacc and bottom_inflow: corrects the markers first if these hold
// moves that they have not seen. The mesh check of the same step has done that, unless the run restarts
// at a step that was no mesh check in the frame's run.
void correct_pending_markers(const Param& param, Variables& var);
void surface_processes(const Param& param, const Variables& var, array_t& coord, tensor_t& stress, tensor_t& strain, \
                       tensor_t& strain_rate, double_vec& plstrain, double_vec& volume, \
                       SurfaceInfo& surfinfo, std::vector<MarkerSet*> &markersets, \
                       int_vec2D& elemmarkers, int_vec2D& markers_in_elem,
                       double *pore_volume_fractions = nullptr);

#endif
