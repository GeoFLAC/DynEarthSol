#ifndef DYNEARTHSOL3D_GEOMETRY_HPP
#define DYNEARTHSOL3D_GEOMETRY_HPP

#include <cmath>
#include <functional>
#include <vector>

#include "matprops.hpp"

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
// compute_volume() for var.volume.
void update_volume(const Variables &var);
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
    // Material and pore partitions must cut the same receiver faces.
    bool pad_faces = true;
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
                              const HalfSpace *half_spaces, int count, double *donor_moment = nullptr,
                              bool pad_faces = true);

// Pairwise intersections of the two median duals within a simplex pair.
// Rows are new corners, columns are old corners.
void corner_overlaps(ConstArrayIndirectAccessor old_coordinate, ConstArrayIndirectAccessor new_coordinate,
                     double (&volume)[NODES_PER_ELEM][NODES_PER_ELEM], bool pad_faces = true);

inline bool overlap_exceeds_cell_volume(double covered, double volume)
{
    return covered - volume > 1e-9 * volume;
}

// Visit each target cell with its intersections above rounding and their total volume, one by one in
// the order of the cells. The intersection list is reused between calls. The visitor must not change a mesh.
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

void compute_dvoldt(const Variables &var, double_vec &dvoldt,
                    double_vec &etmp);

void compute_edvoldt(const Variables &var, double_vec &dvoldt,
                     double_vec &edvoldt);

void update_volume_growth(const Variables &var);
void relax_volume_drift(const Variables &var, double dt);

// ln(a/b) by three terms of 2 atanh((a-b)/(a+b)): within 0.2 % for a/b from 1/e to e. It costs less
// than a call of portable::log(), which keeps the loop of update_volume_growth() from being vectorized.
#pragma acc routine seq
inline double log_ratio(double a, double b)
{
    const double z = (a - b) / (a + b), z2 = z * z;
    return 2 * z * (1 + z2 * (1./3 + z2 / 5));
}

// The volume change of element e that the antilocking correction leaves out of the strain:
// ln(V/V_ref) less the average over the neighbors by the operator of compute_dvoldt and
// compute_edvoldt. Without a relaxation of V_ref (relax_volume_drift()), ln(V/V_ref) is the time
// integral of the volumetric strain rate. update_force() puts a soft stress on the drift, as
// Puso and Solberg (2006) stabilize nodally averaged tetrahedra, and takes it from volumes, not from a
// sum of increments, as the subzonal pressures of Caramana and Shashkov (1998) do. See doc/time-step.md.
#pragma acc routine seq
inline double volume_drift(const Variables &var, int e)
{
    ConstConnAccessor conn = (*var.connectivity)[e];
    double sum = 0;
    for (int i=0; i<NODES_PER_ELEM; ++i)
        sum += (*var.volume_growth_n)[conn[i]];
    return log_ratio((*var.volume)[e], (*var.volume_ref)[e]) - sum / NODES_PER_ELEM;
}

// The law of volume_drift_stress(). The tests read the four numbers from here.
constexpr double drift_penalty_soft = 0.002;       // share of the bulk modulus, in all rock
constexpr double drift_penalty_dilating = 0.2;     // the same at a small drift, times the sine of the dilation angle
constexpr double drift_penalty_knee = 0.001;       // the drift beyond which the second part softens
constexpr double drift_penalty_exponent = 0.75;

// The stress on the volume drift of element e, tension positive:
//     K d [soft + dilating sin(psi) / (1 + |d|/knee)^exponent],   psi: the dilation angle of the flow rule.
// The first part keeps weak rock from collapsing, and is soft, or a thin weak zone gets too strong. The second
// keeps the load of strong rock that dilates, already at a small drift. The numbers were tuned on boxes of
// known limit load and on such zones (doc/time-step.md, 2.2.3).
// The law takes no stress: one that softens at the shear stress of the element makes strong rock vibrate.
#pragma acc routine seq
inline double volume_drift_stress(const Variables &var, int e)
{
    static_assert(drift_penalty_exponent == 0.75, "two square roots take the power");
    const double drift = volume_drift(var, e);
    const double root = std::sqrt(1 + std::fabs(drift) / drift_penalty_knee);
    const double dilating = drift_penalty_dilating * var.mat->sin_dilation(e, (*var.plstrain)[e]) / (root * std::sqrt(root));
    return var.mat->bulkm(e) * drift * (drift_penalty_soft + dilating);
}

void accumulate_drift_work(const Variables &var, double dt);

struct DriftWork { double penalty, internal; };   // J; J/m in 2D
DriftWork drift_work(const Variables &var);

void NMD_stress(const Variables &var, tensor_t& stress, double_vec &dp_nd,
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
// in the checkpoint. When inactive (no top nodes),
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
    double zeff(const double* p) const;             // reference-depth coordinate
    #pragma acc routine seq
    double heff_at(const double* p, double d) const;  // attenuation-table lookup
    double elev(ConstArrayAccessor p) const;
    double zeff(ConstArrayAccessor p) const;
    double heff_at(ConstArrayAccessor p, double d) const;
#ifndef THREED
    // The profile of build(param, var, true), read where the mesh is and without a sort
    // while surfinfo.top_nodes is in order of x; else it calls build(). For the main loop
    // only: during remeshing surfinfo is not up to date.
    void build_elev(const Param& param, const Variables& var);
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

// stressyy, stressyy_n: the out-of-plane stress in plane strain, else null.
void spr_elem_to_node(const Param& param, const Variables& var,
                      const tensor_t& stress, const double_vec* stressyy,
                      tensor_t* stress_n, double_vec* stressyy_n);

void restore_stress_from_ref(const Param& param, const Variables& var,
                             const SurfaceReference& surface, const RemeshScratch& rs,
                             tensor_t* stress, double_vec* stressyy, bool averaged = false);

constexpr int dt_controls_version = 2;
constexpr int dt_controls_v1_size = 11;
double_vec dt_controls(const Param& param);
// The inputs that set an automatic dynamic step through the P-wave cap and the reference
// material: mat.mattype_ref, then K, G, rho0 and alpha of each material.
double_vec dynamic_step_inputs(const Param& param);

class HydraulicStep;
double compute_dt(const Param& param, Variables& var, const HydraulicStep *coupled = nullptr);

// Whether the time loop chooses dt at every step, and not only at the slow updates.
inline bool chooses_dt_every_step(const Param& param)
{
    return param.control.use_global_velocity_scaling || param.control.fluid_mass_option == 1 ||
           param.control.porosity_evolution_option != 0 ||
           (!param.control.has_moving_mesh && param.control.rsf_dtheta_max > 0);
}
// Whether new sediment can introduce a faster Maxwell mode between the slow updates.
bool sediment_limits_dt(const Param& param);
// Whether update_mesh() can change the materials of the elements in this step: surface marker maintenance at
// a mesh check, and deposition into material volume fractions at each step.
bool can_deposit(const Param& param, const Variables& var, int step);
// Whether the time loop can choose a new dt in this step.
bool can_choose_dt(const Param& param, const Variables& var, int step);


void compute_mass(const Param &param, const Variables &var,
                  double max_vbc_val, double_vec &volume_n,
                  double_vec &mass, double_vec &tmass, double_vec &nodal_pressure_storage, double_vec &ymass,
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
