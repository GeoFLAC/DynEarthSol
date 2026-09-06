#ifndef DYNEARTHSOL3D_BC_HPP
#define DYNEARTHSOL3D_BC_HPP

bool is_on_boundary(const Variables &var, int node);
void convert_bc_codes(Param &p);
double find_max_vbc(const BC &bc, double vbc_fallback);
void create_boundary_normals(const Param &param, const Variables &var, array_t &bnormals,
                             double_vec& edge_vec, int* edge_slot);
void create_boundary_edges(const Param &param, const Variables &var, double_vec& edge_vec,
                           int* edge_slot);
// The layout of the vbc_controls() record. A checkpoint without it, or with another layout,
// restarts by applying the conditions at every node.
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
void relax_base_datum(const Param& param, const Variables& var);
bool side_wall_vbc_is_inflow(const BC &bc, int t, double time_in_yr);
bool side_wall_vbc_is_outflow(const BC &bc, int t, double time_in_yr);
void apply_stress_bcs_neumann(const Param& param, const Variables& var, array_t& force);
// Rigid frictionless top platen (bc.vbc_z1 = 8): all top nodes share one
// vertical velocity and slide freely. The platen force is the total vertical
// force on the top nodes, shared in proportion to nodal mass.
// Intersecting supports must leave the top nodes' vertical motion free.
void apply_platen_velocity(const Param& param, const Variables& var, array_t& vel);
void apply_platen_force(const Param& param, const Variables& var, array_t& force);
void surface_plstrain_diffusion(const Variables& var, double_vec& plstrain);
// save_surface_element_volumes(var, *var.volume_old) goes before the surface move and
// restore_top_volumes after correct_surface_element, which reads the saved volumes:
// surface_processes and the MPI surface steps.
void save_surface_element_volumes(const Variables& var, double_vec& volume);
void restore_top_volumes(const Variables& var, double_vec& volume);
void restore_surface_porosity(const Variables& var, const double_vec& surface_pores);
void correct_surface_element(const Param& param, const Variables& var, double_vec& volume,
                             tensor_t& stress, tensor_t& strain, tensor_t& strain_rate, double_vec& plstrain,
                             double *pore_volume_fractions = nullptr);
// Moves the top nodes by this step's surface process and accumulates what the
// mesh-check marker update reads; part of surface_processes(). It is
// compute_surface_dh(), this step's change of each top node (surfinfo.dh), then
// apply_surface_dh(), which moves the top nodes and accumulates.
void update_surface_topography(const Param& param, const Variables& var, array_t& coord,
                               SurfaceInfo& surfinfo);
void compute_surface_dh(const Param& param, const Variables& var, array_t& coord);
void reseat_top_vol_ref(const Variables& var);
void apply_surface_dh(const Param& param, const Variables& var, array_t& coord, SurfaceInfo& surfinfo);
void surface_processes(const Param& param, const Variables& var, array_t& coord, tensor_t& stress, tensor_t& strain, \
                       tensor_t& strain_rate, double_vec& plstrain, double_vec& volume, \
                       SurfaceInfo& surfinfo, std::vector<MarkerSet*> &markersets, \
                       int_vec2D& elemmarkers, int_vec2D& markers_in_elem,
                       double *pore_volume_fractions = nullptr);

#endif
