#ifndef DYNEARTHSOL3D_GEOMETRY_HPP
#define DYNEARTHSOL3D_GEOMETRY_HPP

#include <functional>
#include <vector>

template <typename T>
double dist2(T a, T b);
#pragma acc routine seq
double compute_volume(ConstArrayIndirectAccessor coord);
#pragma acc routine seq
double compute_area_facet(ConstArrayIndirectAccessor coord);
#pragma acc routine seq
double compute_facet_measure(ConstArrayIndirectAccessor coord);
void compute_volume(const array_t &coord, const conn_t &connectivity,
                    double_vec &volume);
void update_element_volumes(Variables &var);
// The point of element e with barycentric coordinates w (NODES_PER_ELEM).
void barycentric_point(const Variables &var, int e, const double *w, double x[NDIMS]);

// Integrals over the intersection, including individual shapes and products
// of new shape i and old shape j when requested.
struct SimplexOverlap {
    double volume = 0;
    double product[NODES_PER_ELEM][NODES_PER_ELEM] = {};
    double donor_moment[NODES_PER_ELEM] = {};
    double target_moment[NODES_PER_ELEM] = {};
};
SimplexOverlap simplex_overlap(ConstArrayIndirectAccessor old_coordinate,
                               ConstArrayIndirectAccessor new_coordinate,
                               bool integrate_shape_products = true,
                               bool integrate_first_moments = false);

struct CellOverlap {
    int donor;
    SimplexOverlap intersection;
};

// The half-space where offset + normal·(x - origin) is not negative.
struct HalfSpace {
    double origin[NDIMS];
    double normal[NDIMS];
    double offset;
};
constexpr int MAX_OVERLAP_HALF_SPACES = 8;

// Volume of the old simplex within the new simplex and the half-spaces,
// and, optionally, the integrals of the old shape functions over that region.
double clipped_simplex_volume(ConstArrayIndirectAccessor old_coordinate,
                              ConstArrayIndirectAccessor new_coordinate,
                              const HalfSpace *half_spaces, int count, double *donor_moment = nullptr);

// Pairwise intersections of the two median duals within a simplex pair.
// Rows are new corners, columns are old corners.
void corner_overlaps(ConstArrayIndirectAccessor old_coordinate, ConstArrayIndirectAccessor new_coordinate,
                     double (&volume)[NODES_PER_ELEM][NODES_PER_ELEM]);

// Visit each target cell with its intersections and their total volume.
// The intersection list is reused between calls.
void visit_cell_overlaps(const array_t &old_coordinate, const conn_t &old_connectivity,
                         const array_t &new_coordinate, const conn_t &new_connectivity,
                         bool integrate_shape_products, bool integrate_first_moments,
                         const std::function<void(int, const std::vector<CellOverlap> &, double)> &visit);

// Match the same simplex regardless of local vertex numbering.
bool match_simplex_vertices(ConstArrayIndirectAccessor old, ConstArrayIndirectAccessor current,
                            int *current_to_old = nullptr);

// Return the largest overlap donor if its vertices match the new cell, or -1.
int matching_cell_donor(const std::vector<CellOverlap> &overlaps, ConstArrayIndirectAccessor cell,
                        const array_t &old_coord, const conn_t &old_connectivity,
                        int *current_to_old = nullptr);

// Return the donor covering a cell up to shared-face roundoff, including
// a contained child of a larger donor, or -1.
int covering_donor(const std::vector<CellOverlap> &overlaps, double volume);

// Volume-weighted P0 projection with a prescribed value on uncovered volume. A cell that one
// donor covers takes that donor's value.
double project_cell_average(const std::vector<CellOverlap> &overlaps, const double_vec &donor_value,
                            double covered_volume, double uncovered_volume, double exterior_value);

// Element centroids (arithmetic mean of the vertex coordinates) into var.coord_e.
// Called once at the very beginning of every time step (and after remeshing) so
// loop functions can read the shared field instead of recomputing it.
void update_elem_centroid(const Variables &var, array_t &coord_e);

void compute_dvoldt(const Variables &var, double_vec &dvoldt,
                    double_vec &etmp);

void compute_edvoldt(const Variables &var, double_vec &dvoldt,
                     double_vec &edvoldt);

void NMD_stress(const Param &param, const Variables &var, tensor_t& stress, double_vec &dp_nd,
                double_vec &etmp, double_vec *stressyy = nullptr);

// Surface-relative reference pressure for SurfaceReference (below): ref_pressure is evaluated
// at the effective depth below the CURRENT surface instead of the fixed datum z = 0,
//     zeff(x,z) = z - h_eff(x,d),   h_eff = sum_m w_m a_m e^{-k_m d},
// where {a_m} is the DCT-I cosine series of the surface elevation z_surf(x)
// (k_m = pi*m/L) and d is the depth below the local surface. e^{-k d} is the
// mean-stress kernel of a harmonic load on an elastic half-space: the k = 0 mode
// (uniform shift) never attenuates, and d <= 0 keeps the full h(x) so the
// free-surface pin at ref_pressure(0) = 0 stays exact. The 3-D build rasterizes the
// top boundary onto a uniform (x,y) grid and uses a separable 2-D DCT-I with
// kernel e^{-|k| d}, |k| = pi*sqrt((m/Lx)^2 + (n/Ly)^2).
// Consumers build local instances from the current mesh, so remeshing needs no extra
// plumbing; only the side-wall support (Variables::side_reference) keeps the initial one,
// in the checkpoint, and the compaction-flow kernels read the per-step var.surf_ref. When inactive (no top nodes),
// elev() returns 0.0 and zeff() returns z -- fixed-datum behavior, bit-exact.
struct SurfaceTopo {
    bool on = false;
    bool atten = false;           // attenuation table below is filled
    double_vec x, z;              // 2-D: top-boundary node coordinates, sorted by x
    // h_eff table: 2-D on (x_i, d_j) [i*ndg + j]; 3-D on (x_i, y_j, d_l)
    // [(i*mgy + j)*ndg + l]. x, y uniform; depth sqrt-spaced d = dmax*(l/(ndg-1))^2
    // (fine near the surface, where the high-k modes die).
    int mg = 0, ndg = 0;
    // The grid counts build() takes (its comments give the reasons), which a stored record must
    // hold: NDG depth rows, mg between NG_MIN and NG_MAX.
    static constexpr int NDG = 65;
#ifdef THREED
    static constexpr int NG_MIN = 33, NG_MAX = 97;
#else
    static constexpr int NG_MIN = 65, NG_MAX = 257;
#endif
    double x0g = 0.0, Lg = 0.0, dmax = 0.0;
    double_vec heff;
#ifdef THREED
    int mgy = 0;
    double y0g = 0.0, Lyg = 0.0;
    double_vec gh;                // 3-D: rasterized surface elevation grid [i*mgy + j]
#endif
    // elev_only: stop after the surface profile, without the attenuation table, so
    // zeff() is columnar, z - z_surf(x): the depth below the local surface that the
    // phase-change rules and the serpentinization grid use. The SPR remap needs the
    // attenuated zeff for its mean-stress reference and builds the full table.
    // water_depth: profile the depth of the water above the surface instead,
    // w = max(control.surf_base_level - z_surf, 0), for elev() and heff_at(); zeff() has no
    // meaning then. A surface with no point below the sea level leaves the instance off.
    void build(const Param& param, const Variables& var, bool elev_only = false,
               bool water_depth = false);
    // p is the full coordinate: double[NDIMS] or an array_t row (accessor overloads).
    // The 2-D/3-D branch is compile-time, so call sites are dimension-agnostic.
    #pragma acc routine seq
    double elev(const double* p) const;             // z_surf at p; 0.0 when !on
    #pragma acc routine seq
    double zeff(const double* p) const;             // reference-depth coord, SOLID references
    #pragma acc routine seq
    double heff_at(const double* p, double d) const;  // attenuation-table lookup (internals)
    #pragma acc routine seq
    double elev(ConstArrayAccessor p) const;
    #pragma acc routine seq
    double zeff(ConstArrayAccessor p) const;
    #pragma acc routine seq
    double heff_at(ConstArrayAccessor p, double d) const;
#ifndef THREED
    // Mean z_surf over [xa, xb], exact for the piecewise-linear profile. build()
    // resamples with this instead of elev() when the DCT grid is coarser than the
    // surface nodes, so unresolved relief is averaged rather than aliased.
    double elev_avg(double xa, double xb) const;
    // The profile on the mg-point grid of the table into s; returns max |s|.
    double sample_profile(double_vec& s) const;
#endif
    // heff from the profile (2-D x, z; 3-D gh), mg, ndg, the grid extent and dmax; sets atten.
    // build() and unpack() share it, so a restart rebuilds the table the run held.
    void tabulate();
    // Every member above but heff, appended flat to out; unpack() reads them back from p and
    // returns the position after them (SurfaceReference::unpack() rebuilds heff). A new member
    // goes into both.
    void pack(double_vec& out) const;
    const double* unpack(const double* p, const double* end);
};

// The reference pressure below the current surface: ref_pressure() at the attenuated zeff() of
// the rock surface and, with bc.has_water_loading, the weight of the water above the surface,
// attenuated alike. The initial stress (update_ref_pressure_e) and the remesh stress remap read
// this one rule, so a remap centers the stress on the rule the initial stress used, evaluated
// on the current surface. A free-normal side wall reads the initial instance for the run.
struct SurfaceReference {
    SurfaceTopo rock, water;      // water: off without water loading or without a wet surface
    void build(const Param& param, const Variables& var);
    #pragma acc routine seq
    double pressure(const Param& param, const double* p) const;   // p: double[NDIMS]
    // Its surface profiles, flat, for the checkpoint and the MPI ranks; unpack() rebuilds the tables.
    double_vec pack() const;
    void unpack(const double_vec& packed);
};

// SurfaceReference::pressure() at each element centroid into ref_pressure_e; the first form
// builds the surface of the current mesh.
void update_ref_pressure_e(const Param &param, const Variables &var, double_vec &ref_pressure_e);
void update_ref_pressure_e(const Param &param, const Variables &var,
                           const SurfaceReference &surface, double_vec &ref_pressure_e);

// The remesh stress remap, in call order. center_/restore_ are the reference
// round trip and always run; the spr_* pair is the recovery and is skipped when
// the rheology has no viscous component (then the remap is the NN interpolation
// plus the round trip, which is what an infinite Maxwell time asks for).
//
// Two orderings the compiler cannot enforce:
//  1. compute_spr_blend_weight BEFORE center_stress_to_ref -- visc() reads the
//     stress trace, so centering changes the weight it would produce.
//  2. restore_stress_from_ref LAST -- it undoes the centering for whatever
//     produced the final centered stress (the blend, or the NN remap alone).
// Each takes the SurfaceReference of its own mesh, built once by the caller: old mesh
// for the weight/centering pair, new mesh for the recovery/restore pair. The
// stress-remap transients they share are remesh()'s RemeshScratch (remesh-scratch.hpp).
struct RemeshScratch;

void compute_spr_blend_weight(const Param& param, const Variables& var, RemeshScratch& rs);

void center_stress_to_ref(const Param& param, const Variables& var,
                          const SurfaceReference& surface, RemeshScratch& rs);

// Nodal-mixed-discretization smoothing of an element-centered scalar field (anti-checkerboard /
// anti-locking): volume-weighted lump element->node, then average node->element, in place. Same
// operator as compute_dvoldt+compute_edvoldt / NMD_stress. ntmp (nnode) and etmp (nelem) are scratch.
void smooth_elem_field(const Variables &var, double_vec &efield,
                       double_vec &ntmp, double_vec &etmp);
// Same operator restricted to elements with gate[e] <= 0.5 (gate = var.cf_gate_e): gated
// elements neither lend nor receive and come back 0 (sealed barrier), or keep their own value
// (keep = true, the facet gate's phi row); conservative on the ungated set either way.
// The NMD drift of the total form, d = ln(V/V_ref) - smooth(ln(V/V_ref)), into vol_drift.
void update_nmd_drift(const Variables &var, double_vec &vol_drift);
void smooth_elem_field_masked(const Variables &var, double_vec &efield,
                              double_vec &ntmp, double_vec &etmp,
                              const double_vec &gate, bool keep = false);

// Smooth a tensor strain-rate field with the same NMD operator as smooth_elem_field,
// applied per component. Used on the step right after a remesh (var.just_remeshed), under compaction flow only.
void smooth_strain_rate(const Variables &var, tensor_t &strain_rate,
                        double_vec &ntmp, double_vec &etmp);

// stressyy, stressyy_n: the out-of-plane stress in plane strain, else null.
void spr_elem_to_node(const Param& param, const Variables& var,
                      const tensor_t& stress, const double_vec* stressyy,
                      tensor_t* stress_n, double_vec* stressyy_n, double_vec* pf_n);

void restore_stress_from_ref(const Param& param, const Variables& var,
                             const SurfaceReference& surface, const RemeshScratch& rs,
                             tensor_t* stress, double_vec* stressyy, double_vec* fluid_pressure,
                             bool averaged = false);

constexpr int dt_controls_version = 2;
constexpr int dt_controls_v1_size = 11;
double_vec dt_controls(const Param& param);

double compute_dt(const Param& param, Variables& var);


// Pseudo-inertial mass scaling for the quasi-static (dynamic-relaxation) solver.
// Single source of truth for the pseudo speeds and the xReyn Reynolds cap that
// compute_dt() and compute_mass() must agree on: dt_elastic is derived from the
// same pseudo wave speed that defines the inertial density, or the CFL breaks.
//
// Two velocity scales feed the formulas:
//  - vel_bc: caller's boundary-velocity scale. The consumers historically differ
//    here — compute_dt folds in the surface-process velocity, compute_mass
//    receives var.max_vbc_val — so it is passed in per caller.
//  - vel_global: var.max_global_vel_mag — max nodal velocity magnitude, floored
//    by control.vbc_fallback (see find_max_vbc). Must be up to date when called.
//
// Pure function of scalars (no Variables) so the CFL invariant is unit-testable:
// see tests.cxx:test_mass_scaling().
//
struct MassScaling {
    double speed_mass;  // pseudo speed defining rho_inert in compute_mass and
                        //   in compute_dt's Reynolds check:
                        //   max_global_vel_mag/strain_inert (strain_inert path)
                        //   or vel_bc*inertial_scaling (legacy path). On the
                        //   strain_inert path the velocity is floored at
                        //   control.strain_inert_vbc_fallback when it is > 0.
    double speed_atp;   // max_global_vel_mag*inertial_scaling
                        //   (use_global_velocity_scaling path)
    double rho_cap;     // Reynolds cap on rho_inert so that pseudo
                        //   Re = rho*v*L/visc_min <= xReyn; 0 = disabled
};

MassScaling compute_mass_scaling(const Param& param, double visc_min,
                                 double vel_bc, double vel_global);

void compute_mass(const Param &param, const Variables &var,
                  double max_vbc_val, double_vec &volume_n,
                  double_vec &mass, double_vec &tmass, double_vec &hmass, double_vec &ymass,
                  elem_cache &tmp_result, bool rebuild_hydraulics = true);


#pragma acc routine seq
double elem_quality(const array_t &coord, const conn_t &connectivity,
                    const double_vec &volume, int e);

double worst_elem_quality(const array_t &coord, const conn_t &connectivity,
                          const double_vec &volume, int &worst_elem);

// Local dual-time factors on the fixed mechanical reference mesh.
// Caller-owned element scratch arrays are reused for the lifetime of a solve.
// With PT_option=1 (ADR) only effective_viscosity is written; stress_fraction,
// mobility and height may then be empty.
void compute_pt_factors(const Param& param, const Variables& var,
                        double_vec& stress_fraction, double_vec& mobility,
                        double_vec& height, double_vec& effective_viscosity);

// Gershgorin fictitious mass for PT_option=1, from compute_pt_factors'
// effective viscosity. elem_rows holds nelem*NODES_PER_ELEM*NDIMS entries.
void compute_pt_mass(const Variables& var, const double_vec& effective_viscosity,
                     double_vec& elem_rows, array_t& mass);
#endif
