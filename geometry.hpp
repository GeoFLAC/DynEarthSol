#ifndef DYNEARTHSOL3D_GEOMETRY_HPP
#define DYNEARTHSOL3D_GEOMETRY_HPP

#include <functional>
#include <vector>

#include <algorithm>
#include <cmath>

// "Up" and depth for mesh.geometry_option. In a box (0) up is +z and the elevation of x is
// x[NDIMS-1] exactly. With 1 (centred at the origin) up is radial and the elevation is
// |x| - mesh.outer_radius. Both are negative below the top surface. The forms taking radius
// read 0 as a box, for code that keeps no Param.
inline double top_radius(const Param &param)
{
    return param.mesh.geometry_option == 0 ? 0 : param.mesh.outer_radius;
}

#pragma acc routine seq
inline double elevation(double radius, const double *x)
{
    if (radius == 0) return x[NDIMS-1];
    double r2 = 0;
    for (int d=0; d<NDIMS; ++d) r2 += x[d] * x[d];
    return std::sqrt(r2) - radius;
}

#pragma acc routine seq
inline double elevation(const Param &param, const double *x)
{
    return elevation(top_radius(param), x);
}

#pragma acc routine seq
inline double elevation(const Param &param, ConstArrayAccessor x)
{
    double c[NDIMS];
    for (int d=0; d<NDIMS; ++d) c[d] = x[d];
    return elevation(top_radius(param), c);
}

// A 2D geometry_option 1 domain that closes on itself: it has no side walls, and its top
// surface runs on past angle_min.
inline bool is_full_annulus(const Mesh &mesh)
{
#ifdef THREED
    return false;   // angle_min and angle_max are 2D only
#else
    return mesh.geometry_option == 1 && sector_span(mesh) >= 360;
#endif
}

// A 3D geometry_option 1 domain that closes on itself (mesh.chunk_option 2): no walls.
inline bool is_full_shell(const Mesh &mesh)
{
#ifdef THREED
    return mesh.geometry_option == 1 && mesh.chunk_option == 2;
#else
    (void)mesh;
    return false;
#endif
}

// A full annulus or shell: it encloses the origin, which is not part of it.
inline bool is_closed_domain(const Mesh &mesh)
{
    return is_full_annulus(mesh) || is_full_shell(mesh);
}

// Where x lies along a 2D top surface, which orders it: x[0] in a box; with geometry_option 1,
// the arc length at mesh.outer_radius from the middle angle mid (radians from +z toward +x) of
// the sector, positive toward angle_max. A full annulus is cut at angle_min.
#pragma acc routine seq
inline double middle_angle(const Param &param)
{
    return 0.5 * (param.mesh.angle_min + param.mesh.angle_max) * DEG2RAD;
}

#pragma acc routine seq
inline double along_surface(double radius, double mid, const double *x)
{
    if (radius == 0) return x[0];
    return radius * xz_angle_from(x[0], x[NDIMS-1], mid);
}

#pragma acc routine seq
inline double along_surface(const Param &param, ConstArrayAccessor x)
{
#ifdef THREED
    return x[0];  // a 3D surface is not ordered along a line
#else
    double c[NDIMS];
    for (int d=0; d<NDIMS; ++d) c[d] = x[d];
    return along_surface(top_radius(param), middle_angle(param), c);
#endif
}

#ifndef THREED
// Signed angle from a to b about the origin, positive from +z toward +x.
#pragma acc routine seq
inline double radial_edge_angle(ConstArrayAccessor a, ConstArrayAccessor b)
{
    return std::atan2(a[1]*b[0] - a[0]*b[1], a[0]*b[0] + a[1]*b[1]);
}
#endif

// The sag of a chord between two points angle apart (radians) on a sphere of radius r.
inline double chord_sag(double r, double angle)
{
    return r * (1 - std::cos(0.5 * angle));
}

// Moves x along its radius onto the sphere of radius r.
#pragma acc routine seq
template <class X>
inline void put_at_radius(double r, X x)
{
    double r2 = 0;
    for (int d=0; d<NDIMS; ++d) r2 += x[d] * x[d];
    const double scale = r / std::sqrt(r2);
    for (int d=0; d<NDIMS; ++d) x[d] *= scale;
}

// The most a chord of a spherical shell's top or bottom may sag: a tenth (a heuristic) of an
// element's height across the shell, mesh.zlength over its layers of about mesh.resolution.
inline double sphere_sag_limit(const Mesh &m)
{
    return 0.1 * m.zlength / std::max(1.0, std::ceil(m.zlength / m.resolution));
}

// Unit vector against gravity at x.
#pragma acc routine seq
inline void up_direction(const Param &param, const double *x, double up[NDIMS])
{
    if (param.mesh.geometry_option == 0) {
        for (int d=0; d<NDIMS-1; ++d) up[d] = 0;
        up[NDIMS-1] = 1;
        return;
    }
    double r2 = 0;
    for (int d=0; d<NDIMS; ++d) r2 += x[d] * x[d];
    const double inv_r = 1 / std::sqrt(r2);
    for (int d=0; d<NDIMS; ++d) up[d] = x[d] * inv_r;
}

template <typename T>
double dist2(T a, T b);
#pragma acc routine seq
double compute_volume(ConstArrayIndirectAccessor coord);

// Outward normal of an oriented facet, scaled by its length (2D) or area (3D).
#pragma acc routine seq
inline void facet_area_normal(ConstArrayIndirectAccessor coord, double normal[NDIMS])
{
    double a[NDIMS];
    for (int d = 0; d < NDIMS; ++d) a[d] = coord[1][d] - coord[0][d];
#ifdef THREED
    double b[NDIMS];
    for (int d = 0; d < NDIMS; ++d) b[d] = coord[2][d] - coord[0][d];
    normal[0] = (a[1] * b[2] - a[2] * b[1]) / 2;
    normal[1] = (a[2] * b[0] - a[0] * b[2]) / 2;
    normal[2] = (a[0] * b[1] - a[1] * b[0]) / 2;
#else
    normal[0] = a[1];
    normal[1] = -a[0];
#endif
}

#pragma acc routine seq
double compute_area_facet(const Param &param, ConstArrayIndirectAccessor coord);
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

void compute_dvoldt(const Variables &var, double_vec &dvoldt,
                    double_vec &etmp);

void compute_edvoldt(const Variables &var, double_vec &dvoldt,
                     double_vec &edvoldt);

void NMD_stress(const Variables &var, tensor_t& stress, double_vec &dp_nd,
                double_vec &etmp, double_vec *stressyy = nullptr, bool porous_only = false);

// Surface-relative reference pressure for SPR remeshing: ref_pressure is evaluated
// at the effective depth below the CURRENT surface instead of the fixed datum z = 0,
//     zeff(x,z) = z - h_eff(x,d),   h_eff = sum_m w_m a_m e^{-k_m d},
// where d is the depth below the local surface. Use a DCT-I on an open profile
// (k_m = pi*m/L) and a periodic Fourier series in a full annulus (k_m = 2*pi*m/L).
// e^{-k d} is the mean-stress kernel of a harmonic load on an elastic half-space: the k = 0 mode
// (uniform shift) never attenuates, and d <= 0 keeps the full h(x) so the
// free-surface pin at ref_pressure(0) = 0 stays exact. The 3-D build rasterizes the
// top boundary onto a uniform (x,y) grid and uses a separable 2-D DCT-I with
// kernel e^{-|k| d}, |k| = pi*sqrt((m/Lx)^2 + (n/Ly)^2).
// No persistent state: consumers build local instances from the current mesh, so
// remeshing and restart need no extra plumbing. When inactive (no top nodes),
// elev() returns 0.0 and zeff() returns z -- fixed-datum behavior, bit-exact.
struct SurfaceTopo {
    bool on = false;
    bool atten = false;           // attenuation table below is filled
    double_vec x, z;              // 2-D: the top nodes' along_surface() and elevation(), in order
                                  // (a full annulus repeats each end beyond the other)
    double radius = 0, mid_angle = 0;  // 2-D: for along_surface(); radius 0 in a box and 3-D
                                       // (a 3-D chunk's is rchunk below)
    // h_eff table: 2-D on (x_i, d_j) [i*ndg + j]; 3-D on (x_i, y_j, d_l)
    // [(i*mgy + j)*ndg + l]. x, y uniform; depth sqrt-spaced d = dmax*(l/(ndg-1))^2
    // (fine near the surface, where the high-k modes die).
    int mg = 0, ndg = 0;
    double x0g = 0.0, Lg = 0.0, dmax = 0.0;
    double_vec heff;
#ifdef THREED
    int mgy = 0;
    double y0g = 0.0, Lyg = 0.0;
    double_vec gh;                // 3-D: rasterized surface elevation grid [i*mgy + j]
    // The 3-D grid is on (u, v), its heights elevation(rchunk, p); in a box u = x and v = y. In a
    // chunk both are distances at the outer radius: a great-circle chunk's gnomonic coordinates
    // along xax and yax at its centre cen; a lon/lat chunk's longitude and latitude from lonc and
    // latc, the longitude scaled by cos(latc).
    double rchunk = 0;            // a chunk's outer radius; 0 in a box
    bool lonlat = false;          // a lon/lat chunk
    double cen[3] = {0, 0, 0}, xax[3] = {0, 0, 0}, yax[3] = {0, 0, 0};
    double lonc = 0, latc = 0, coslatc = 1;
    #pragma acc routine seq
    void uv(const double* p, double &u, double &v) const
    {
        if (rchunk == 0) { u = p[0]; v = p[1]; return; }
        if (lonlat) {
            const double r = std::sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2]);
            u = rchunk * coslatc * std::remainder(std::atan2(p[1], p[0]) - lonc, 2 * M_PI);
            v = rchunk * (std::asin(p[2] / r) - latc);
            return;
        }
        const double d = p[0]*cen[0] + p[1]*cen[1] + p[2]*cen[2];
        u = rchunk * (p[0]*xax[0] + p[1]*xax[1] + p[2]*xax[2]) / d;
        v = rchunk * (p[0]*yax[0] + p[1]*yax[1] + p[2]*yax[2]) / d;
    }
#endif
    // elev_only: stop after the surface profile, without the attenuation table, so
    // zeff() is columnar, z - z_surf(x): the depth below the local surface that the
    // phase-change rules and the serpentinization grid use. The SPR remap needs the
    // attenuated zeff for its mean-stress reference and builds the full table.
    void build(const Param& param, const Variables& var, bool elev_only = false);
    // p is the full coordinate: double[NDIMS] or an array_t row (accessor overloads).
    // The 2-D/3-D branch is compile-time, so call sites are dimension-agnostic.
    #pragma acc routine seq
    double elev(const double* p) const;             // z_surf at p; 0.0 when !on
    #pragma acc routine seq
    double zeff(const double* p) const;             // reference-depth coordinate
    #pragma acc routine seq
    double along(const double* p) const { return along_surface(radius, mid_angle, p); }
    #pragma acc routine seq
    double heff_at(const double* p, double d) const;  // attenuation-table lookup
    double elev(ConstArrayAccessor p) const;
    double zeff(ConstArrayAccessor p) const;
    double heff_at(ConstArrayAccessor p, double d) const;
#ifndef THREED
private:
    bool periodic = false;
    #pragma acc routine seq
    double elev_at(double xq) const;  // xq is along the surface
    // Exact mean of the piecewise-linear profile over a sampling cell.
    double elev_avg(double xa, double xb) const;
#endif
};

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
// Each takes the SurfaceTopo of its own mesh, built once by the caller: old mesh
// for the weight/centering pair, new mesh for the recovery/restore pair. The
// stress-remap transients they share are remesh()'s RemeshScratch (remesh-scratch.hpp).
struct RemeshScratch;

void compute_spr_blend_weight(const Param& param, const Variables& var, RemeshScratch& rs);

void center_stress_to_ref(const Param& param, const Variables& var,
                          const SurfaceTopo& topo, RemeshScratch& rs);

// stressyy, stressyy_n: the out-of-plane stress in plane strain, else null.
void spr_elem_to_node(const Param& param, const Variables& var,
                      const tensor_t& stress, const double_vec* stressyy,
                      tensor_t* stress_n, double_vec* stressyy_n);

void restore_stress_from_ref(const Param& param, const Variables& var,
                             const SurfaceTopo& topo, const RemeshScratch& rs,
                             tensor_t* stress, double_vec* stressyy, bool averaged = false);

constexpr int dt_controls_version = 3;
constexpr int dt_controls_v1_size = 11;
constexpr int dt_controls_v2_size = 13;
double_vec dt_controls(const Param& param);
double surface_diffusivity_max(const Param& param);

double compute_dt(const Param& param, Variables& var);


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
