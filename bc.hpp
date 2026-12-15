#ifndef DYNEARTHSOL3D_BC_HPP
#define DYNEARTHSOL3D_BC_HPP

bool is_on_boundary(const Variables &var, int node);
void convert_bc_codes(Param &p);
#ifndef THREED
double lowest_elevation(const Param &param, const Variables &var);
// A held normal value v tapered across the bottom shear zone of this thickness (SideBC::taper):
// times dz / thickness where the height dz above the lowest node (lowest_elevation) is below it.
#pragma acc routine seq
inline double bottom_taper(double v, double dz, double thickness)
{
    return (thickness > 0. && dz < thickness) ? v * dz / thickness : v;
}
#endif
uint held_spheres(const Param &param, double time);
void keep_held_radii(const Param &param, const Variables &var, array_t &coord);
#pragma acc routine seq
bool remove_parts(const double basis[NDIMS][NDIMS], int k, double r[NDIMS], double &left,
                  double tiny = 1e-12);
#pragma acc routine seq
bool add_to_basis(double basis[NDIMS][NDIMS], int &k, double r[NDIMS], double tiny = 1e-12);
// Two wall normals count as one where what is left of one off the other (add_to_basis) is below
// this part of its squared length: the squared sine of 1e-12 rad between them, a heuristic.
constexpr double SAME_WALL_SIN2 = 1e-24;
#pragma acc routine seq
bool slide_to_radius(double x[NDIMS], double r2, const double basis[NDIMS][NDIMS], int k);
uint walls_moving_nodes(const Param &param, const Variables &var);
double find_max_vbc(const BC &bc);
void create_boundary_normals(const Param &param, const Variables &var, array_t &bnormals,
                             double_vec& edge_vec, int* edge_slot);
void use_radial_wall_normals(const Param &param, array_t &bnormals);
void create_boundary_edges(const Param &param, const Variables &var, double_vec& edge_vec,
                           int* edge_slot);
// The layout of the vbc_controls() record: 2 keeps a taper flag for every side, 1 (also read)
// for the axis-aligned sides only. A checkpoint without it, or with another layout, restarts by
// applying the conditions at every node.
constexpr int vbc_controls_version = 2;
double_vec vbc_controls(const Param &param, const Variables &var);
double_vec legacy_vbc_controls(const Param &param, const Variables &var);
bool apply_changed_vbcs(const Param &param, const Variables &var, const double_vec &saved,
                        int version, array_t &vel);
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
bool side_wall_vbc_is_inflow(const Param &param, int t, double time_in_yr);
bool side_wall_vbc_is_outflow(const Param &param, int t, double time_in_yr);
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
void correct_surface_element(const Param& param, const Variables& var, double_vec& volume,
                             tensor_t& stress, tensor_t& strain, tensor_t& strain_rate, double_vec& plstrain);
// Moves the top nodes and accumulates changes for the mesh-check marker update.
// Adaptive spherical diffusion can take several substeps on the advected mesh.
void update_surface_topography(const Param& param, const Variables& var, array_t& coord,
                                SurfaceInfo& surfinfo, bool distributed = false);
void compute_surface_dh(const Param& param, const Variables& var, array_t& coord);
#ifdef USEMPI
void share_surface_dh(const Variables& var);
#endif
#ifndef THREED
// Explicit timestep limit from the radial surface diffusion stencil, before dt_fraction.
// A compact MPI kernel reads its own nodes so compute_dt() can reduce the limits together.
double radial_surface_dt_limit(const Param& param, const Variables& var);
#endif
void apply_surface_dh(const Param& param, const Variables& var, array_t& coord, SurfaceInfo& surfinfo);
void surface_processes(const Param& param, const Variables& var, array_t& coord, tensor_t& stress, tensor_t& strain, \
                       tensor_t& strain_rate, double_vec& plstrain, double_vec& volume, \
                       SurfaceInfo& surfinfo, std::vector<MarkerSet*> &markersets, \
                       int_vec2D& elemmarkers, int_vec2D& markers_in_elem);

#endif
