// Focused tests of real DES routines: force assembly in update_force and its
// undamped output, PT velocity constraints and residual norm, material trials and
// Mohr-Coulomb returns, the 3x3 eigensolver, and hydraulic, thermal and
// point-source updates.
// Modes: -DBASE (5-arg update_force) / -DB0 (6-arg, with the force_undamped output).
// Mesh: two elements sharing node 0, identical constant stress -> cancellation at node 0.
// Force cases: cancellation, Neumann traction, damping exclusion, body force.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "parameters.hpp"
#include "fields.hpp"
#include "hydraulics.hpp"
#include "hydraulic_response.hpp"
#include "point_sources.hpp"
#include "bc.hpp"
#include "rheology.hpp"
#include "pseudo_transient.hpp"
#include "utils.hpp"
#include <limits>
#include "matprops.hpp"
#include "geometry.hpp"
#include "3x3-C/dsyevh3.h"

#ifndef ATOL
#define ATOL 1e-9
#endif
#ifndef RTOL
#define RTOL 1e-14
#endif

static int nfail = 0;
static int npass = 0;

static bool close(double x, double y) {
    return std::fabs(x - y) <= ATOL + RTOL * std::fabs(x) + RTOL * std::fabs(y);
}

static void check(const char* what, double got, double expected) {
    if (close(got, expected)) { ++npass; }
    else { ++nfail; std::printf("FAIL %s: got %.17g expected %.17g\n", what, got, expected); }
}

// Allocate a fixture, and each array whose address goes into var, with new: a
// kernel follows var's pointers, and the OpenACC build's managed memory covers
// the heap but not the stack. An array passed by reference may stay on the stack.
struct Fixture {
    Variables var;
    Param param{};
    array_t coord, vel, force, force_residual;
#ifdef B0
    array_t force_undamped;
#endif
    conn_t connectivity;
    tensor_t stress;
    elem_cache tmp_result;
    double_vec volume;
    double_vec temperature, pressure, pressure_increment, porosity;
    double_vec thermal_mass, heat_source, old_temperature, hydraulic_mass;
    double_vec volume_rate, balance, matrix_pressure;
    uint_vec boundary_flags;
    tensor_t strain_rate, strain;
    int_vec2D markers;
    int_vec etmp_int;
    double_vec ntmp, etmp;

    Fixture() {}
};

static void build_mesh(Fixture& m) {
    // Node layout: global 0 is shared by both elements (local 0 in each).
    // Elem 0 non-shared nodes: global 1..NDIMS (unit simplex, positive orientation).
    // Elem 1 non-shared nodes: global NDIMS+1 .. 2*NDIMS (reflected through origin).
    const int nnode = 1 + 2 * NDIMS;
    const int nelem = 2;
    m.var.nnode = nnode;
    m.var.nelem = nelem;
    m.var.time = 0;
    m.var.steps = 0;

    m.coord.resize(nnode);
    m.vel.resize(nnode);
    m.force.resize(nnode);
    m.force_residual.resize(nnode);
#ifdef B0
    m.force_undamped.resize(nnode);
#endif
    m.connectivity.resize(nelem);
    m.stress.resize(nelem);
    m.tmp_result.resize(nelem);
    m.volume.assign(nelem, 0.0);

    // Element 0: unit simplex in positive octant.
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        for (int d = 0; d < NDIMS; ++d)
            m.coord[i][d] = (i == d + 1) ? 1.0 : 0.0;
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        m.connectivity[0][i] = i;
    m.volume[0] = (NDIMS == 2) ? 0.5 : (1.0 / 6.0);

    // Element 1: reflected through origin. In 3D swap local 1 and 2 to keep
    // positive orientation (mirror flips handedness).
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        int g = (i == 0) ? 0 : NDIMS + i;
        for (int d = 0; d < NDIMS; ++d)
            m.coord[g][d] = -(i == d + 1 ? 1.0 : 0.0);
    }
    for (int i = 0; i < NODES_PER_ELEM; ++i) {
        if (NDIMS == 3 && i == 1) m.connectivity[1][i] = NDIMS + 2;
        else if (NDIMS == 3 && i == 2) m.connectivity[1][i] = NDIMS + 1;
        else m.connectivity[1][i] = (i == 0) ? 0 : NDIMS + i;
    }
    m.volume[1] = (NDIMS == 2) ? 0.5 : (1.0 / 6.0);

    for (int e = 0; e < nelem; ++e)
        for (int s = 0; s < NSTR; ++s)
            m.stress[e][s] = 0.0;
    for (int i = 0; i < nnode; ++i)
        for (int d = 0; d < NDIMS; ++d) {
            m.vel[i][d] = 0.0;
            m.force[i][d] = 0.0;
            m.force_residual[i][d] = 0.0;
#ifdef B0
            m.force_undamped[i][d] = 0.0;
#endif
        }

    // Full CSR support graph from connectivity.
    m.var.support.arr_data.clear();
    m.var.support.idx_data.assign(nnode + 1, 0);
    m.var.support.lidx_data.clear();
    for (int e = 0; e < nelem; ++e)
        for (int l = 0; l < NODES_PER_ELEM; ++l)
            m.var.support.idx_data[m.connectivity[e][l] + 1]++;
    for (int n = 1; n <= nnode; ++n)
        m.var.support.idx_data[n] += m.var.support.idx_data[n - 1];
    m.var.support.arr_data.assign(m.var.support.idx_data[nnode], 0);
    m.var.support.lidx_data.assign(m.var.support.idx_data[nnode], 0);
    std::vector<int> fill(m.var.support.idx_data.begin(), m.var.support.idx_data.end() - 1);
    for (int e = 0; e < nelem; ++e)
        for (int l = 0; l < NODES_PER_ELEM; ++l) {
            int n = m.connectivity[e][l];
            int pos = fill[n]++;
            m.var.support.arr_data[pos] = e;
            m.var.support.lidx_data[pos] = l;
        }
    m.var.support.rebind();

    m.var.coord = &m.coord;
    m.var.connectivity = &m.connectivity;
    m.var.stress = &m.stress;
    m.var.volume = &m.volume;
    m.var.vel = &m.vel;
    m.var.force = &m.force;
    m.var.force_residual = &m.force_residual;
    m.var.tmp_result = &m.tmp_result;
    m.var.strain_rate = &m.strain_rate;

    convert_bc_codes(m.param);  // every code and value 0
    m.param.control.gravity = 0.0;
    m.param.control.damping_option = 0;
    m.param.control.damping_factor = 0.0;
    m.param.ic.has_body_force_adjustment = true;
    m.ntmp.resize(m.var.nnode);
    m.etmp.resize(m.var.nelem);
    m.var.ntmp = &m.ntmp;
    m.var.etmp = &m.etmp;
}

// Uniform temperature, pore pressure and pending pressure increment on the
// fixture's nodes, one marker of material 0 per element, and var bound to them.
static void bind_fields(Fixture& m, double temperature, double pressure = 0,
                        double pressure_increment = 0) {
    m.temperature.assign(m.var.nnode, temperature);
    m.pressure.assign(m.var.nnode, pressure);
    m.pressure_increment.assign(m.var.nnode, pressure_increment);
    m.markers.assign(m.var.nelem, int_vec(1, 1));
    m.var.temperature = &m.temperature;
    m.var.ppressure = &m.pressure;
    m.var.pending_pressure_drop = &m.pressure_increment;
    m.var.elemmarkers = &m.markers;
}

// Rebuild the fixture's material and seed its element pore fractions.
static void reset_material(Fixture& m) {
    m.var.porosity = &m.porosity;
    initialize_porosity(m.param, m.var);
    renew(m.var.mat, m.param, m.var);
}

static void run_update_force(Fixture& m) {
#ifdef BASE
    update_force(m.param, m.var, m.force, m.force_residual, m.tmp_result);
#else
    update_force(m.param, m.var, m.force, m.force_residual, m.tmp_result, &m.force_undamped);
    // The residual is the undamped force, bit for bit.
    for (int n=0; n<m.var.nnode; ++n)
        for (int d=0; d<NDIMS; ++d) {
            const double r = m.force_residual[n][d], u = m.force_undamped[n][d];
            if (std::memcmp(&r, &u, sizeof(double))) {
                ++nfail;
                std::printf("FAIL residual differs from the undamped force at %d,%d\n", n, d);
            } else ++npass;
        }
    // Supplying force_undamped must not change force or force_residual: reevaluate
    // the same assembly with the default null argument and compare exact bits.
    std::vector<double> force_before, residual_before;
    for (int n=0; n<m.var.nnode; ++n)
        for (int d=0; d<NDIMS; ++d) {
            force_before.push_back(m.force[n][d]);
            residual_before.push_back(m.force_residual[n][d]);
        }
    update_force(m.param, m.var, m.force, m.force_residual, m.tmp_result);
    for (int n=0; n<m.var.nnode; ++n)
        for (int d=0; d<NDIMS; ++d) {
            const int k = n*NDIMS+d;
            const double f = m.force[n][d], r = m.force_residual[n][d];
            if (std::memcmp(&f, &force_before[k], sizeof(double)) ||
                std::memcmp(&r, &residual_before[k], sizeof(double))) {
                ++nfail;
                std::printf("FAIL optional output changed assembly at %d,%d\n", n, d);
            } else ++npass;
        }
#endif
}

// Case 1: identical constant stress in both elements -> net internal force at shared node 0 is 0.
static void test_cancellation() {
    std::printf("[cancellation]\n");
    Fixture* m = new Fixture();
    build_mesh(*m);
    const double sx = 0.7, sy = -0.3, sz = 0.5, sxy = 0.2, sxz = -0.1, syz = 0.4;
    m->stress[0][0] = sx; m->stress[0][1] = sy; m->stress[0][2] = sz;
    if (NSTR > 3) { m->stress[0][3] = sxy; m->stress[0][4] = sxz; m->stress[0][5] = syz; }
    m->stress[1][0] = sx; m->stress[1][1] = sy; m->stress[1][2] = sz;
    if (NSTR > 3) { m->stress[1][3] = sxy; m->stress[1][4] = sxz; m->stress[1][5] = syz; }

    run_update_force(*m);

    // The residual at the shared node is the assembled sum, not one element's
    // term: with identical stress in both elements it is 0, as the force is.
    for (int d = 0; d < NDIMS; ++d) {
        char name[64];
        snprintf(name, sizeof name, "cancel f0[%d]", d);
        check(name, m->force[0][d], 0.0);
        snprintf(name, sizeof name, "cancel r0[%d]", d);
        check(name, m->force_residual[0][d], 0.0);
#ifdef B0
        snprintf(name, sizeof name, "cancel u0[%d]", d);
        check(name, m->force_undamped[0][d], 0.0);
#endif
    }
    delete m;
}

static void test_facet_pressure_moments()
{
    std::printf("[hydrostatic facet pressure moments]\n");
    Fixture* m = new Fixture();
    build_mesh(*m);
    bind_fields(*m, 273.);
    m->etmp_int.resize(m->var.nelem);
    m->var.etmp_int = &m->etmp_int;
    m->param.control.gravity = 1.;
    m->param.bc.has_water_loading = true;
    m->param.bc.sea_water_density = 100.;
    for (int i=0; i<nbdrytypes; ++i) m->param.bc.*side_vbc_code[i] = i == iboundz1 ? 0 : 1;
    convert_bc_codes(m->param);
    constexpr int facet = NDIMS;
    std::vector<std::pair<int,int>> facets{{0,facet}};
    int_vec nodes;
    for (int j=0; j<NODES_PER_FACET; ++j) {
        const int n = m->connectivity[0][NODE_OF_FACET[facet][j]];
        nodes.push_back(n);
        for (int d=0; d<NDIMS; ++d) m->coord[n][d] = 0.;
    }
    m->coord[nodes[1]][NDIMS-1] = -1.;
#ifdef THREED
    m->coord[nodes[2]][1] = 1.;
#endif
    m->var.bfacets[iboundz1] = &facets;
    m->var.bnodes[iboundz1] = &nodes;
    m->param.mesh.force_balanced_stress_remap = true;
    m->param.bc.consistent_pressure_load = false;
    m->param.control.surf_base_level = 1.;
    array_t legacy_force(m->var.nnode, 0.);
    apply_stress_bcs(m->param, m->var, legacy_force);
    #pragma acc wait
    for (int n : nodes) {
#ifdef THREED
        check("legacy water load with stress remap", legacy_force[n][0], -200./9.);
#else
        check("legacy water load with stress remap", legacy_force[n][0], 75.);
#endif
    }
    m->param.mesh.force_balanced_stress_remap = false;
    m->param.bc.consistent_pressure_load = true;
    for (double sea_level : {1., -.5}) {
        m->param.control.surf_base_level = sea_level;
        array_t force(m->var.nnode,0.);
        apply_stress_bcs(m->param,m->var,force);
        #pragma acc wait
        for (int j=0; j<NODES_PER_FACET; ++j) {
            double expected;
#ifdef THREED
            // Unit right triangle with p = [100,200,100]. At the lower sea level
            // a similar triangular cap of area 1/8 is wet, with a 50 Pa peak.
            expected = sea_level > 0. ? -(j == 1 ? 600. : 500.)/24. : -(j == 1 ? 75. : 12.5)/48.;
#else
            // Unit edge. At the lower sea level only its deepest half is wet.
            expected = sea_level > 0. ? (j == 1 ? 500. : 400.)/6. : (j == 1 ? 62.5 : 12.5)/6.;
#endif
            check("hydrostatic nodal pressure load",force[nodes[j]][0],expected);
        }
    }
#ifdef THREED
    m->coord[nodes[2]][NDIMS-1] = -1.;
    array_t force(m->var.nnode,0.);
    apply_stress_bcs(m->param,m->var,force);
    #pragma acc wait
    check("hydrostatic quadrilateral dry corner",force[nodes[0]][0],-75./48.);
    for (int j=1; j<NODES_PER_FACET; ++j)
        check("hydrostatic quadrilateral wet corners",force[nodes[j]][0],-212.5/48.);
#endif
    delete m->var.mat;
    delete m;
}

// A free-normal side wall above its initial surface, where that surface lay below the sea,
// carries the water above it: the load that the z1 water loading puts on the same facet.
static void test_side_wall_above_seafloor()
{
    std::printf("[side wall above the initial seafloor]\n");
    Fixture* m = new Fixture();
    build_mesh(*m);
    bind_fields(*m, 273.);
    m->etmp_int.resize(m->var.nelem);
    m->var.etmp_int = &m->etmp_int;
    m->param.control.gravity = 1.;
    m->param.bc.has_water_loading = true;
    m->param.bc.sea_water_density = 100.;
    m->param.control.surf_base_level = 1.;
    constexpr int facet = NDIMS;
    std::vector<std::pair<int,int>> facets{{0,facet}};
    int_vec nodes;
    for (int j=0; j<NODES_PER_FACET; ++j) {
        const int n = m->connectivity[0][NODE_OF_FACET[facet][j]];
        nodes.push_back(n);
        for (int d=0; d<NDIMS; ++d) m->coord[n][d] = 0.;
    }
    m->coord[nodes[1]][NDIMS-1] = -1.;
#ifdef THREED
    m->coord[nodes[2]][1] = 1.;
#endif
    // The initial rock surface, flat at z = -2: below the facet and below the sea. Its rock is
    // denser than the water, so the wall's reference pressure differs from the water's.
    m->param.mat.mattype_ref = 0;
    m->param.mat.rho0.assign(1, 300.);
    m->var.side_reference = new SurfaceReference;
    SurfaceTopo& rock = m->var.side_reference->rock;
    rock.on = true;
#ifdef THREED
    rock.mg = rock.mgy = 2;
    rock.x0g = rock.y0g = -10.;
    rock.Lg = rock.Lyg = 20.;
    rock.gh.assign(4, -2.);
#else
    rock.x = {-10., 10.};
    rock.z = {-2., -2.};
#endif
    for (int i : {iboundx1, iboundz1}) {
        m->var.bfacets[i] = &facets;
        m->var.bnodes[i] = &nodes;
    }
    for (bool consistent : {false, true}) {
        m->param.bc.consistent_pressure_load = consistent;
        array_t water(m->var.nnode, 0.), wall(m->var.nnode, 0.);
        for (int free_side : {iboundz1, iboundx1}) {
            for (int i=0; i<nbdrytypes; ++i) m->param.bc.*side_vbc_code[i] = i == free_side ? 0 : 1;
            convert_bc_codes(m->param);
            apply_stress_bcs(m->param, m->var, free_side == iboundz1 ? water : wall);
            #pragma acc wait
        }
        for (int n : nodes)
            for (int d=0; d<NDIMS; ++d)
                check(consistent ? "consistent wall load above the seafloor" : "wall load above the seafloor",
                      wall[n][d], water[n][d]);
    }
    delete m->var.side_reference;
    delete m->var.mat;
    delete m;
}

// Case 2: Neumann traction on facet away from shared node.
// Facet 0 of element 0 (nodes 1..NDIMS): positive outward normal components.
// type 1 -> x-direction only. Each facet node gets T*normal[d]/NODES_PER_FACET.
static void test_traction() {
    std::printf("[traction]\n");
    Fixture* m = new Fixture();
    build_mesh(*m);
    const double T = 0.9;
    m->var.bfacets[iboundx0] = new std::vector<std::pair<int,int>>;
    m->var.bfacets[iboundx0]->push_back(std::make_pair(0, 0));
    m->param.bc.stress_bc_x0 = 1;
    m->param.bc.stress_val_x0 = T;
    convert_bc_codes(m->param);
    m->param.ic.has_body_force_adjustment = false;

    run_update_force(*m);

    // Facet 0 of the unit simplex: area-weighted outward normal.
    // 2D edge (1,0)-(0,1): normal = (1,1), nx = 1. 3D face: normal = (0.5,0.5,0.5).
    const double nx = (NDIMS == 2) ? 1.0 : 0.5;
    const double add = T / NODES_PER_FACET;
    for (int l = 1; l < NODES_PER_ELEM; ++l) {
        int g = l; // facet 0 nodes are global 1..NDIMS
        char name[64];
        snprintf(name, sizeof name, "traction f%d[0]", g);
        check(name, m->force[g][0], add * nx);
        for (int d = 1; d < NDIMS; ++d) {
            snprintf(name, sizeof name, "traction f%d[%d]", g, d);
            check(name, m->force[g][d], 0.0);
        }
#ifdef B0
        snprintf(name, sizeof name, "traction u%d[0]", g);
        check(name, m->force_undamped[g][0], add * nx);
#endif
    }
    char name[64];
    snprintf(name, sizeof name, "traction f0[0]");
    check(name, m->force[0][0], 0.0);
#ifdef B0
    snprintf(name, sizeof name, "traction u0[0]");
    check(name, m->force_undamped[0][0], 0.0);
#endif
    m->param.bc.side[iboundx0].stress_axis = SideBC::facet_normal_stress;
    m->param.bc.side[iboundx0].stress_value = -T;
    run_update_force(*m);
    for (int d=0; d<NDIMS; ++d) {
        double resultant=0;
        for (int n=0; n<m->var.nnode; ++n) resultant+=m->force[n][d];
        check("oblique facet normal-stress resultant",resultant,-T*nx);
        for (int l=1; l<NODES_PER_ELEM; ++l)
            check("normal stress distributed over facet nodes",m->force[l][d],-add*nx);
    }
    delete m->var.bfacets[iboundx0];
    delete m;
}

static void test_platen() {
    std::printf("[Rigid platen momentum, resultant and virtual work]\n");
    auto* m=new Fixture();build_mesh(*m);
    const int nn=m->var.nnode,last=nn-1;
    auto& mass=m->hydraulic_mass;
    auto& flags=m->boundary_flags;
    mass.assign(nn,1); flags.assign(nn,0);
    mass[0]=2;mass[last]=5;
    flags[0]=flags[last]=BOUNDZ1;
    m->var.mass=&mass;m->var.bcflag=&flags;m->var.bnodes[iboundz1]=new int_vec{0,last};m->param.bc.vbc_z1=8;
    for (int n=0;n<nn;++n)
        for (int d=0;d<NDIMS;++d) {
            m->vel[n][d]=n+d+1;
            m->force[n][d]=2*n-d;
        }
    const array_t old_velocity=m->vel,old_force=m->force;
    const double common=(2*old_velocity[0][NDIMS-1]+5*old_velocity[last][NDIMS-1])/7;
    const double resultant=old_force[0][NDIMS-1]+old_force[last][NDIMS-1];
    apply_platen_velocity(m->param,m->var,m->vel);
    apply_platen_force(m->param,m->var,m->force);
    double power_velocity=0,power_force=0;
    for (int n=0;n<nn;++n)
        for (int d=0;d<NDIMS;++d) {
            const bool on_plate=(flags[n]&BOUNDZ1) && d==NDIMS-1;
            check("platen velocity and tangential freedom",m->vel[n][d],
                  on_plate ? common:old_velocity[n][d]);
            check("platen force and tangential freedom",m->force[n][d],
                  on_plate ? mass[n]*resultant/7:old_force[n][d]);
            power_velocity+=old_force[n][d]*m->vel[n][d];
            power_force+=m->force[n][d]*old_velocity[n][d];
        }
    check("platen projections preserve virtual work",power_velocity,power_force);
    const array_t projected=m->vel;
    apply_platen_velocity(m->param,m->var,m->vel);
    for (int n=0;n<nn;++n)
        for (int d=0;d<NDIMS;++d) {
            const double before=projected[n][d],after=m->vel[n][d];
            check("platen velocity projection is bitwise idempotent",
                  std::memcmp(&before,&after,sizeof(double))==0,1);
        }
    delete m->var.bnodes[iboundz1];
    delete m;
}

// Case 3: damping_option=2 -> force damped, undamped output not.
static void test_damping() {
    std::printf("[damping]\n");
    Fixture* m = new Fixture();
    build_mesh(*m);
    const double sx = 0.6;
    m->stress[0][0] = sx;
    m->param.control.damping_option = 2;
    m->param.control.damping_factor = 0.25;
    for (int i = 0; i < m->var.nnode; ++i)
        for (int d = 0; d < NDIMS; ++d)
            m->vel[i][d] = 1.0;

    run_update_force(*m);

    // Node 1 (local 1 of elem 0): shpdx[1]=1, others 0 -> tr = sx*vol, force = -sx*vol.
    const double vol = (NDIMS == 2) ? 0.5 : (1.0 / 6.0);
    const double undamped = -sx * vol;
    const double damped = undamped * (1.0 - 0.25);
    char name[64];
    snprintf(name, sizeof name, "damping f1[0]");
    check(name, m->force[1][0], damped);
#ifdef B0
    snprintf(name, sizeof name, "damping u1[0]");
    check(name, m->force_undamped[1][0], undamped);
#endif
    update_force(m->param, m->var, m->force, m->force_residual,
                 m->tmp_result, nullptr, 0, false);
    check("PT damping bypass", m->force[1][0], undamped);
    apply_damping(m->param, m->var, m->force);
    #pragma acc wait
    check("accepted legacy damping", m->force[1][0], damped);
    delete m;
}

// A node on one oblique n boundary that holds its normal: the reaction along the normal goes
// before componentwise damping, so the force along the wall is damped by its own size alone.
static void test_oblique_wall_damping() {
    std::printf("[damping on an oblique wall]\n");
    Fixture* m = new Fixture();
    m->var.nnode = 1;
    m->var.time = 0;
    m->var.bcflag = new uint_vec(1, BOUNDN0);
    m->var.bnormals = new array_t(nbdrytypes);
    m->var.vel = &m->vel;
    m->vel.resize(1);
    m->force.resize(1);
    m->param.bc.vbc_n0 = 1;
    convert_bc_codes(m->param);
    m->param.control.damping_option = 1;
    m->param.control.damping_factor = 0.5;

    // Unit normal and tangent in the x-z plane; the node moves along the tangent.
    double n[NDIMS] = {}, tangent[NDIMS] = {};
    n[0] = 0.6;
    n[NDIMS-1] = 0.8;
    tangent[0] = 0.8;
    tangent[NDIMS-1] = -0.6;
    for (int d=0; d<NDIMS; ++d) {
        (*m->var.bnormals)[iboundn0][d] = n[d];
        m->vel[0][d] = tangent[d];
    }
    for (double along_wall : {0., 2.}) {
        for (int d=0; d<NDIMS; ++d) m->force[0][d] = 10 * n[d] + along_wall * tangent[d];
        remove_slant_wall_normal_force(m->param, m->var, m->force);
        apply_damping(m->param, m->var, m->force);
        #pragma acc wait
        double projected = 0, normal = 0;
        for (int d=0; d<NDIMS; ++d) {
            projected += m->force[0][d] * tangent[d];
            normal += m->force[0][d] * n[d];
        }
        check("force along an oblique wall after damping", projected, 0.5 * along_wall);
        check("normal force on an oblique wall after damping", normal, 0.0);
    }
    delete m->var.bnormals;
    delete m->var.bcflag;
    delete m;
}

#ifdef THREED
static void test_corner_damping() {
    std::printf("[damping at intersecting walls]\n");
    Fixture* m = new Fixture();
    m->var.nnode = 1;
    m->var.time = 0;
    m->var.bcflag = new uint_vec(1, BOUNDX1 | BOUNDN0);
    m->var.bnormals = new array_t(nbdrytypes);
    m->var.vel = &m->vel;
    m->vel.resize(1);
    m->force.resize(1);
    m->param.bc.vbc_x1 = 1;
    m->param.bc.vbc_n0 = 1;
    convert_bc_codes(m->param);
    m->param.control.damping_option = 1;
    m->param.control.damping_factor = 0.5;

    const double tangent[NDIMS] = {0, 0.8, -0.6};
    const double n[NDIMS] = {1, 0.6, 0.8};
    for (int d=0; d<NDIMS; ++d) {
        (*m->var.bnormals)[iboundn0][d] = n[d] / std::sqrt(2.0);
        m->vel[0][d] = tangent[d];
    }
    for (double along_edge : {0., 2.}) {
        for (int d=0; d<NDIMS; ++d)
            m->force[0][d] = (d == 0) + (*m->var.bnormals)[iboundn0][d] + along_edge * tangent[d];
        remove_slant_wall_normal_force(m->param, m->var, m->force);
        apply_damping(m->param, m->var, m->force);
        #pragma acc wait
        double projected = 0;
        for (int d=0; d<NDIMS; ++d) projected += m->force[0][d] * tangent[d];
        check("free-edge force after damping", projected, 0.5 * along_edge);
    }
    delete m->var.bnormals;
    delete m->var.bcflag;
    delete m;
}
#endif

static void test_body_force() {
    std::printf("[body force]\n");
    Fixture* m = new Fixture();
    build_mesh(*m);
    bind_fields(*m, 273.0);
    m->strain_rate.resize(m->var.nelem);
    m->etmp_int.resize(m->var.nelem);
    m->var.strain_rate = &m->strain_rate;
    m->var.etmp_int = &m->etmp_int;
    // Suppress gravity-induced boundary tractions to isolate the body load.
    // Neumann tractions are exercised separately, using the real BC routine.
    m->param.bc.vbc_x0 = m->param.bc.vbc_x1 = m->param.bc.vbc_y0 = m->param.bc.vbc_y1 = 1;
    m->param.bc.vbc_z0 = m->param.bc.vbc_z1 = 1;
    m->param.bc.vbc_n0 = m->param.bc.vbc_n1 = m->param.bc.vbc_n2 = m->param.bc.vbc_n3 = 1;
    convert_bc_codes(m->param);
    auto& p = m->param.mat;
    p.nmat = 1;
    p.rheol_type = MatProps::rh_elastic;
    p.rho0 = {2500.0}; p.alpha = {0.0}; m->param.ic.porosity = {0.2};
    p.bulk_modulus = {1e9}; p.shear_modulus = {1e9};
    p.visc_exponent = {1.0}; p.visc_coefficient = {1.0};
    p.biot_coeff = {1.0}; p.heat_capacity = {1.0};
    p.therm_cond = {1.0}; p.fluid_bulk_modulus = 2e9; p.grain_compressibility = {1.0/37e9};
    p.fluid_rho0 = 1200;
    p.hydraulic_perm = {1e-12}; p.fluid_visc = 1e-3;
    m->param.control.gravity = 9.8;
    m->param.control.has_hydraulic_diffusion = true;
    m->param.control.damping_option = 2;
    m->param.control.damping_factor = 0.25;
    reset_material(*m);
    run_update_force(*m);
    // Each simplex distributes its weight equally among its vertices. The
    // shared vertex receives two contributions, all other vertices one.
    const double weight = (2500.0*0.8 + 1200.0*0.2)*9.8*m->volume[0];
    for (int n=0; n<m->var.nnode; ++n)
        for (int d=0; d<NDIMS; ++d) {
            const double raw = d == NDIMS-1 ? -weight*(n == 0 ? 2 : 1)/NODES_PER_ELEM : 0;
            check("damped gravity", m->force[n][d], raw*0.75);
#ifdef B0
            check("undamped gravity", m->force_undamped[n][d], raw);
#endif
        }
    m->param.control.has_hydraulic_diffusion=true;
    m->param.control.is_quasi_static=false;
    m->param.control.inertial_scaling=1;
    m->var.max_vbc_val=m->var.max_global_vel_mag=0.01;
    check("saturated reference lithostat",ref_pressure(m->param,-2.5),2240*9.8*2.5);
    double_vec volume_n(m->var.nnode),mass(m->var.nnode),tmass(m->var.nnode),
               hmass(m->var.nnode),ymass(m->var.nnode);
    for(bool global : {false,true}) {
        m->param.control.use_global_velocity_scaling=global;
        compute_mass(m->param,m->var,0.01,volume_n,mass,tmass,hmass,ymass,m->tmp_result);
        #pragma acc wait
        for(int n=0;n<m->var.nnode;++n)
            check("dynamic saturated nodal mass",mass[n],2240*m->volume[0]*(n==0 ? 2 : 1)/NODES_PER_ELEM);
    }
    m->param.control.has_hydraulic_diffusion=false;
    run_update_force(*m);
    for(int n=0;n<m->var.nnode;++n) {
        const double dry_weight=2500*9.8*m->volume[0]*(n==0 ? 2 : 1)/NODES_PER_ELEM;
        check("dry body weight with nonzero porosity",m->force[n][NDIMS-1],-0.75*dry_weight);
    }
#ifdef B0
    // A horizontal unit foundation: uniform upward displacement must reduce
    // the vertical supporting force by rho*g*area*displacement. This checks
    // the physical spring stiffness independently of the PT iteration scheme.
    std::printf("[PT trial foundation load]\n");
    m->param.control.damping_option = 0;
    m->param.bc.has_winkler_foundation = true;
    m->param.mesh.zlength = 1;
    m->var.compensation_pressure = 40000;
    m->param.bc.vbc_z0 = 0;
    convert_bc_codes(m->param);
    m->var.bfacets[iboundz0] = new std::vector<std::pair<int,int>>{{0,NDIMS}};
    m->var.bnodes[iboundz0] = new int_vec;
    for (int l=0;l<NODES_PER_FACET;++l)
        m->var.bnodes[iboundz0]->push_back(NODE_OF_FACET[NDIMS][l]);
    std::vector<double> coords;
    for (int n=0;n<m->var.nnode;++n) {
        for (int d=0;d<NDIMS;++d) coords.push_back(m->coord[n][d]);
        m->vel[n][NDIMS-1] = 0.25;
    }
    for (bool wet : {false,true}) {
        m->param.control.has_hydraulic_diffusion = wet;
        update_force(m->param,m->var,m->force,m->force_residual,m->tmp_result,&m->force_undamped);
        double baseline=0;
        for (int n=0;n<m->var.nnode;++n) baseline+=m->force_undamped[n][NDIMS-1];
        // Boundary assembly reuses tmp_result. The PT rounding floor needs the
        // node sums of the absolute element forces as assembled before that.
        auto* magnitude = new array_t(m->var.nnode);
        update_force(m->param,m->var,m->force,m->force_residual,m->tmp_result,
                     &m->force_undamped,0,false,magnitude);
        // Saturated elements weigh their solid and water; dry ones their solid only.
        const double rho = wet ? 2240 : 2500;
        for (int n=0;n<m->var.nnode;++n)
            for (int d=0;d<NDIMS;++d)
                check("node force magnitude survives boundary scratch",(*magnitude)[n][d],
                      d==NDIMS-1 ? rho*9.8*m->volume[0]*(n==0 ? 2 : 1)/NODES_PER_ELEM : 0);
        delete magnitude;
        const double area = NDIMS==2 ? 1 : 0.5;
        for (double dt : {0.5,1.0,0.5,0.0}) {
            update_force(m->param,m->var,m->force,m->force_residual,m->tmp_result,&m->force_undamped,dt);
            double total=0;
            for (int n=0;n<m->var.nnode;++n) total+=m->force_undamped[n][NDIMS-1];
            check("foundation incremental force",total-baseline,-rho*9.8*area*dt*0.25);
            int k=0;
            for (int n=0;n<m->var.nnode;++n) for (int d=0;d<NDIMS;++d)
                check("trial loads preserve coordinates",m->coord[n][d],coords[k++]);
        }
    }

    // Water loading on a side with more facets than the mesh has elements, every facet of
    // both: the load is the sum of the loads of each facet alone.
    std::printf("[support load on more facets than elements]\n");
    m->param.bc.has_winkler_foundation = false;
    m->param.control.has_hydraulic_diffusion = false;
    m->param.bc.has_water_loading = true;
    m->param.bc.sea_water_density = 1000;
    m->param.control.surf_base_level = 10;
    m->param.bc.vbc_z1 = 0;
    convert_bc_codes(m->param);
    m->var.bnodes[iboundz1] = new int_vec;
    for (int n=0;n<m->var.nnode;++n) m->var.bnodes[iboundz1]->push_back(n);
    std::vector<std::pair<int,int>> every;
    for (int e=0;e<m->var.nelem;++e)
        for (int f=0;f<FACETS_PER_ELEM;++f) every.push_back({e,f});
    auto load = [&](const std::vector<std::pair<int,int>>& facets) {
        m->var.bfacets[iboundz1] = new std::vector<std::pair<int,int>>(facets);
        update_force(m->param,m->var,m->force,m->force_residual,m->tmp_result,&m->force_undamped);
        delete m->var.bfacets[iboundz1];
        std::vector<double> f;
        for (int n=0;n<m->var.nnode;++n) for (int d=0;d<NDIMS;++d) f.push_back(m->force_undamped[n][d]);
        return f;
    };
    const std::vector<double> dry = load({}), all = load(every);
    std::vector<double> sum(dry.size(), 0.0);
    for (const auto& facet : every) {
        const std::vector<double> one = load({facet});
        for (std::size_t k=0;k<sum.size();++k) sum[k] += one[k] - dry[k];
    }
    for (std::size_t k=0;k<sum.size();++k)
        check("support load of every facet",all[k]-dry[k],sum[k]);
    delete m->var.bnodes[iboundz1];
    delete m->var.bfacets[iboundz0];
    delete m->var.bnodes[iboundz0];
#endif
    delete m->var.mat;
    delete m;
}


// Independent geometric oracles: identity, one normal, two normal constraints.
// Also check projector algebra and prescribed velocities using the real dispatch.
static void test_constraints() {
    std::printf("[PT velocity constraints]\n");
    Fixture* m = new Fixture();
    build_mesh(*m);
    auto* flags = new uint_vec(m->var.nnode, 0);
    auto* normals = new array_t(nbdrytypes, 0.0);
    auto* c = new VelocityConstraints(m->var.nnode);
    m->var.bcflag = flags;
    m->var.bnormals = normals;
    m->var.time = 0;
    m->param.bc.vbc_val_z1_loading_period = 1;
    m->param.bc.vbc_period_x0_time_in_yr = {0,1};
    m->param.bc.vbc_period_x1_time_in_yr = {0,1};
    m->param.bc.vbc_period_x0_ratio = {1,1};
    m->param.bc.vbc_period_x1_ratio = {1,1};
    for (int k=0;k<4;++k) {
        m->var.vbc_vertical_div_x0[k] = m->var.vbc_vertical_div_x1[k] = k/3.;
        m->var.vbc_vertical_ratio_x0[k] = m->var.vbc_vertical_ratio_x1[k] = 1;
    }
    const double a = 0.6, b = 0.8;
    (*normals)[iboundn0][0] = a;
    (*normals)[iboundn0][NDIMS-1] = b;
    for (int scenario=0;scenario<5;++scenario) {
        std::printf("  scenario %d\n", scenario);
        m->param.bc.vbc_x0 = scenario == 2 ? 1 : 0;
        m->param.bc.vbc_val_x0 = 2;
        m->param.bc.vbc_n0 = scenario == 3 ? 11 : (scenario == 4 ? 3 : 1);
        m->param.bc.vbc_val_n0 = 3;
        convert_bc_codes(m->param);
        for (int n=0;n<m->var.nnode;++n)
            (*flags)[n] = scenario == 0 ? 0 : (1U << iboundn0) | (scenario == 2 ? BOUNDX0 : 0);
        build_velocity_constraints(m->param,m->var,*c);
        for (int n=0;n<m->var.nnode;++n) {
            const int rank = scenario == 0 ? NDIMS : (scenario == 2 ? NDIMS-2 : (scenario == 4 ? 0 : NDIMS-1));
            check("free rank",c->free_rank[n],rank);
            for (int d=0;d<NDIMS;++d) {
                double po = 0;
                for(int j=0;j<NDIMS;++j) {
                    double pp = 0;
                    for(int k=0;k<NDIMS;++k) pp += c->projector[n][d*NDIMS+k]*c->projector[n][k*NDIMS+j];
                    check("P squared",pp,c->projector[n][d*NDIMS+j]);
                    check("P symmetry",c->projector[n][d*NDIMS+j],c->projector[n][j*NDIMS+d]);
                    po += c->projector[n][d*NDIMS+j]*c->prescribed[n][j];
                }
                check("P offset",po,0);
                m->vel[n][d] = d+5;
            }
        }
        project_free_vectors(m->var,*c,m->vel,true);
        for(int n=0;n<m->var.nnode;++n) {
            if(scenario == 0) for(int d=0;d<NDIMS;++d) check("free identity",m->vel[n][d],d+5);
            else if(scenario == 3) check("horizontal normal",m->vel[n][0],3);
            else check("normal velocity",a*m->vel[n][0]+b*m->vel[n][NDIMS-1],3);
            if(scenario == 2) check("earlier normal retained",m->vel[n][0],2);
            for(int d=0;d<NDIMS;++d) m->force[n][d] = m->vel[n][d];
        }
        apply_vbcs(m->param,m->var,m->vel,false,true);
        for(int n=0;n<m->var.nnode;++n)
            for(int d=0;d<NDIMS;++d) check("affine fixed point",m->vel[n][d],m->force[n][d]);
    }
#ifdef THREED
    // Period-scaled normal motion must coexist with PT's homogeneous map;
    // lateral shear remains unscaled by the normal-velocity period table.
    m->var.time = 0.5*YEAR2SEC;
    m->param.bc.vbc_x0 = 0;
    m->param.bc.vbc_y0 = 0;
    m->param.bc.vbc_period_x0_ratio = {2,4};
    m->param.bc.vbc_period_y0_time_in_yr = {0,1};
    m->param.bc.vbc_period_y0_ratio = {4,6};
    m->param.bc.vbc_val_x0 = m->param.bc.vbc_val_y0 = 2;
    m->param.bc.vbc_val_x0_l = m->param.bc.vbc_val_y0_l = 7;
    for (int axis=0; axis<NDIMS-1; ++axis) {
        int& code = axis == 0 ? m->param.bc.vbc_x0 : m->param.bc.vbc_y0;
        for (int type : {1,3,4,5,6,7}) {
            code = type;
            convert_bc_codes(m->param);
            for (int n=0;n<m->var.nnode;++n) (*flags)[n] = axis == 0 ? BOUNDX0 : BOUNDY0;
            for (bool homogeneous : {false,true}) {
                for (int n=0;n<m->var.nnode;++n)
                    for (int d=0;d<NDIMS;++d) m->vel[n][d] = 11;
                apply_vbcs(m->param,m->var,m->vel,homogeneous,true);
                #pragma acc wait
                const double prescribed = homogeneous ? 0 : 1;
                const double normal = type == 4 ? 11 : (type == 5 ? 0 : prescribed*2*(axis == 0 ? 3 : 5));
                const double shear = type == 1 ? 11 : (type == 4 || type == 5 ? prescribed*2 :
                                                      (type == 6 ? prescribed*7 : 0));
                for (int n=0;n<m->var.nnode;++n) {
                    check("period-scaled side normal",m->vel[n][axis],normal);
                    check("unscaled lateral shear",m->vel[n][1-axis],shear);
                    check("vertical side constraint",m->vel[n][NDIMS-1],type == 1 || type == 6 || type == 7 ? 11 : 0);
                }
            }
        }
        code = 0;
        convert_bc_codes(m->param);
    }
#endif
    delete c; delete normals; delete flags; delete m;
}


// control.iterative_return_mapping_option of the material fixtures; main runs
// the Mohr-Coulomb tests with each option.
static int return_mapping_option = 0;

// One-material element fields for constitutive updates on the test mesh.
struct MaterialFixture {
    Fixture* m;
    tensor_t* strain;
    double_vec *yy, *dp, *visc, *pls, *dpls, *friction, *state, *div;
    MaterialFixture(int model, double alpha) {
        m = new Fixture();
        build_mesh(*m);
        const int ne=m->var.nelem;
        strain = new tensor_t(ne,0.);
        yy = new double_vec(ne,0.);
        dp = new double_vec(ne,0.);
        visc = new double_vec(ne,1e9);
        pls = new double_vec(ne,0.);
        dpls = new double_vec(ne,0.);
        friction = new double_vec(ne,0.6);
        state = new double_vec(ne,10.);
        div = new double_vec(ne,0.);
        m->strain_rate.resize(ne,0.);
        bind_fields(*m,300.,10.,-10.);
        m->var.strain=strain; m->var.stressyy=yy; m->var.dpressure=dp;
        m->var.viscosity=visc; m->var.plstrain=pls; m->var.delta_plstrain=dpls;
        m->var.dyn_fric_coeff=friction; m->var.state_variable=state;
        m->var.edvoldt=div; m->var.strain_rate=&m->strain_rate;
        m->var.dt=0.1; m->var.time=1;
        auto& p=m->param.mat;
        p.nmat=1; p.rheol_type=model; p.is_plane_strain=NDIMS==2;
        p.rho0={2500}; p.alpha={0}; m->param.ic.porosity={0.2};
        p.bulk_modulus={1e9}; p.shear_modulus={1e9};
        p.visc_exponent={1}; p.visc_coefficient={1};
        p.visc_activation_energy={0}; p.visc_activation_volume={0};
        p.visc_min=p.visc_max=1e9;
        p.biot_coeff={alpha}; p.heat_capacity={1}; p.therm_cond={1}; p.fluid_bulk_modulus=2e9; p.grain_compressibility={1.0/37e9};
        p.pls0={1}; p.pls1={2}; p.cohesion0=p.cohesion1={1e8};
        p.friction_angle0=p.friction_angle1={0};
        p.dilation_angle0=p.dilation_angle1={0}; p.tension_max=1e8;
        m->param.control.has_hydraulic_diffusion=true;
        m->param.control.is_using_mixed_stress=true;
        m->param.control.iterative_return_mapping_option=return_mapping_option;
        reset_material(*m);
    }
    ~MaterialFixture() {
        delete m->var.mat;
        delete strain; delete yy; delete dp; delete visc; delete pls; delete dpls;
        delete friction; delete state; delete div; delete m;
    }
    // Uniform principal trial stress with zero plastic history.
    void set_principal(const double trial[3]) {
        for(int e=0;e<m->var.nelem;++e) {
            for(int d=0;d<NDIMS;++d) m->stress[e][d]=trial[d];
            for(int d=NDIMS;d<NSTR;++d) m->stress[e][d]=0;
            (*yy)[e]=trial[2];
            (*pls)[e]=(*dpls)[e]=0;
        }
    }
    void set_material() { reset_material(*m); }
    void update(bool trial = true) {
        update_stress(m->param,m->var,m->stress,*yy,*dp,*visc,*strain,*pls,*dpls,
                      m->strain_rate,m->pressure,m->pressure_increment,m->vel,
                      *friction,*state,trial);
        #pragma acc wait
    }
};


static void test_material_trials() {
    std::printf("[PT material pressure and repeated trials]\n");
    for (int model : {MatProps::rh_elastic, MatProps::rh_maxwell, MatProps::rh_viscous,
                      MatProps::rh_ep, MatProps::rh_evp}) {
        for (double alpha : {0.,0.6,1.}) {
            MaterialFixture f(model, alpha);
            Fixture* m = f.m;
            const int ne=m->var.nelem, nn=m->var.nnode;
            tensor_t* strain=f.strain;
            double_vec *yy=f.yy, *dp=f.dp, *visc=f.visc, *pls=f.pls, *dpls=f.dpls,
                       *friction=f.friction, *state=f.state;
            auto* heat = new double_vec(ne,7.);
            auto* pending_heat = new double_vec(ne,17.);
            m->var.shear_heating_rate = heat;
            m->var.pending_shear_heat = pending_heat;
            m->var.plastic_volume_strain_increment = new double_vec(ne,19.);
            m->var.recoverable_dilation = new double_vec(ne,23.);
            m->param.control.has_shear_heating = true;
            auto& p=m->param.mat;
            auto* baseline=new MechanicalState(ne);
            baseline->capture(m->var);
            if (model==MatProps::rh_elastic || model==MatProps::rh_ep) {
                update_stress(m->param,m->var,m->stress,*yy,*dp,*visc,*strain,*pls,*dpls,
                              m->strain_rate,m->pressure,m->pressure_increment,m->vel,
                              *friction,*state,true,true);
                #pragma acc wait
                for(int e=0;e<ne;++e) {
                    for(int d=0;d<NSTR;++d)
                        check("initial equilibrium ignores pending pressure",m->stress[e][d],0);
                    check("initial pressure yy unchanged",(*yy)[e],0);
                }
                for(int n=0;n<nn;++n) {
                    check("initial pressure level preserved",m->pressure[n],10);
                    check("initial pending pressure preserved",m->pressure_increment[n],-10);
                }
            }
            {
                MatProps *original_mat = m->var.mat;
                p.alpha = {1e-5};
                m->var.mat = new MatProps(m->param,m->var);
                auto* old_temperature = new double_vec(nn,299.);
                m->var.old_temperature = old_temperature;
                baseline->restore(m->var);
                update_stress(m->param,m->var,m->stress,*yy,*dp,*visc,*strain,*pls,*dpls,
                              m->strain_rate,m->pressure,m->pressure_increment,m->vel,*friction,*state,true);
                #pragma acc wait
                for(int e=0;e<ne;++e) {
                    check("reversible thermal and pressure shifts do not heat",(*heat)[e],0);
                    check("thermal trial retains pending energy",(*pending_heat)[e],17);
                }
                delete m->var.mat;
                m->var.mat = original_mat;
                m->var.old_temperature = nullptr;
                delete old_temperature;
                p.alpha = {0};
            }
            for (int trial=0;trial<5;++trial) {
                baseline->restore(m->var);
                update_stress(m->param,m->var,m->stress,*yy,*dp,*visc,*strain,*pls,*dpls,
                              m->strain_rate,m->pressure,m->pressure_increment,m->vel,*friction,*state,true);
                #pragma acc wait
                for(int e=0;e<ne;++e) {
                    for(int d=0;d<NSTR;++d) {
                        check("pressure-only total stress",m->stress[e][d],d<NDIMS?-10*alpha:0);
                        check("zero strain",(*strain)[e][d],0);
                    }
                    if(NDIMS==2) check("plane strain pressure yy",(*yy)[e],-10*alpha);
                    check("pressure trace",(*dp)[e],-30*alpha);
                    check("plastic history",(*pls)[e],0);
                    check("pressure-only increment has no shear heat",(*heat)[e],0);
                    check("constitutive trial retains pending energy",(*pending_heat)[e],17);
                    check("plastic increment",(*dpls)[e],0);
                    check("state unchanged",(*state)[e],10);
                    // Deliberately contaminate every snapshot scalar to check restore.
                    (*m->var.plastic_volume_strain_increment)[e]=99;
                    (*yy)[e]=(*dp)[e]=(*visc)[e]=(*pls)[e]=(*dpls)[e]=(*friction)[e]=(*state)[e]=99;
                }
                baseline->restore(m->var);
                for(int e=0;e<ne;++e) {
                    check("restore stressyy exact",(*m->var.stressyy)[e]==baseline->stressyy[e],1);
                    check("restore dpressure exact",(*m->var.dpressure)[e]==baseline->dpressure[e],1);
                    check("restore viscosity exact",(*m->var.viscosity)[e]==baseline->viscosity[e],1);
                    check("restore plstrain exact",(*m->var.plstrain)[e]==baseline->plstrain[e],1);
                    check("restore delta_plstrain exact",(*m->var.delta_plstrain)[e]==baseline->delta_plstrain[e],1);
                    check("restore dyn_fric_coeff exact",(*m->var.dyn_fric_coeff)[e]==baseline->dyn_fric_coeff[e],1);
                    check("restore state_variable exact",(*m->var.state_variable)[e]==baseline->state_variable[e],1);
                    check("restore plastic volume exact",
                          (*m->var.plastic_volume_strain_increment)[e]==baseline->plastic_volume_strain_increment[e],1);
                    check("trial retains recoverable dilation",(*m->var.recoverable_dilation)[e],23);
                }
            }
            // Nonzero shear increment: a discarded trial must not accumulate
            // total strain, while Maxwell/EVP use one physical relaxation interval.
            for (int trial=0;trial<5;++trial) {
                baseline->restore(m->var);
                for(int e=0;e<ne;++e) m->strain_rate[e][NDIMS]=0.02;
                update_stress(m->param,m->var,m->stress,*yy,*dp,*visc,*strain,*pls,*dpls,
                              m->strain_rate,m->pressure,m->pressure_increment,m->vel,*friction,*state,true);
                #pragma acc wait
                double shear=4e6;
                if(model==MatProps::rh_viscous) shear=4e7;
                if(model==MatProps::rh_maxwell || model==MatProps::rh_evp) shear/=1.05;
                for(int e=0;e<ne;++e) {
                    check("single shear strain increment",(*strain)[e][NDIMS],0.002);
                    check("constitutive shear",m->stress[e][NDIMS],shear);
                    check("friction restored",(*friction)[e],0.6);
                    check("history restored",(*state)[e],10);
                }
            }
            if (model==MatProps::rh_maxwell && alpha==0) {
                baseline->restore(m->var);
                m->param.control.has_moving_mesh=true;
                m->param.control.use_global_velocity_scaling=true;
                m->var.motion_dt=0.2;
                m->var.volume_old=&m->volume;
                // Steady Maxwell shear: 2 * viscosity * strain rate.
                for (int e=0;e<ne;++e) {
                    m->stress[e][NDIMS]=4e7;
                    m->strain_rate[e][NDIMS]=0.02;
                }
                update_stress(m->param,m->var,m->stress,*yy,*dp,*visc,*strain,*pls,*dpls,
                              m->strain_rate,m->pressure,m->pressure_increment,m->vel,
                              *friction,*state);
                #pragma acc wait
                for (int e=0;e<ne;++e) {
                    check("GVS Maxwell steady shear",m->stress[e][NDIMS],4e7);
                    check("GVS Maxwell motion strain",(*strain)[e][NDIMS],0.004);
                }
                m->param.control.use_global_velocity_scaling=false;
                m->param.control.has_moving_mesh=false;
            }
            if ((model==MatProps::rh_ep || model==MatProps::rh_evp) && alpha==0) {
                double first_plastic=0, first_shear=0;
                for(int trial=0;trial<5;++trial) {
                    baseline->restore(m->var);
                    for(int e=0;e<ne;++e) m->strain_rate[e][NDIMS]=2;
                    update_stress(m->param,m->var,m->stress,*yy,*dp,*visc,*strain,*pls,*dpls,
                                  m->strain_rate,m->pressure,m->pressure_increment,m->vel,*friction,*state,true);
                    #pragma acc wait
                    if(trial==0) { first_plastic=(*pls)[0]; first_shear=m->stress[0][NDIMS]; }
                    check("plastic branch exercised",first_plastic>0,1);
                    for(int e=0;e<ne;++e) {
                        check("plastic history not accumulated",(*pls)[e],first_plastic);
                        check("one plastic increment",(*dpls)[e],first_plastic);
                        check("repeated plastic stress",m->stress[e][NDIMS],first_shear);
                        check("single yielded strain increment",(*strain)[e][NDIMS],0.2);
                    }
                }
            }
            if (model==MatProps::rh_elastic && alpha==0) {
                double first_strength=0;
                for(double slip : {1e-9,1.0,100.0}) {
                    double mu=0.6,theta=10;
                    const auto p=m->var.mat->plastic_props_rsf(0,0,slip,mu,theta,0.1,0,true);
                    const double anphi=p.strength.anphi;
                    if(slip==1e-9) first_strength=anphi;
                    check("initial RSF frozen friction",mu,0.6);
                    check("initial RSF frozen state",theta,10);
                    check("initial RSF independent of pseudo velocity",anphi,first_strength);
                }
            }

            if (model==MatProps::rh_elastic && alpha==0.6) {
                const bool thermal_pressurization = m->param.control.has_thermal_pressurization;
                m->param.control.has_thermal_pressurization = true;
                p.alpha={3e-5};
                f.set_material();
                auto& old_temperature=m->old_temperature;
                old_temperature.assign(nn,290);
                m->var.old_temperature=&old_temperature;
                m->pressure_increment.assign(nn,0);
                for(int trial=0;trial<3;++trial) {
                    baseline->restore(m->var);
                    m->strain_rate.resize(ne,0.0);
                    for(int e=0;e<ne;++e) for(int d=0;d<NSTR;++d) m->strain_rate[e][d]=0;
                    m->pressure_increment.assign(nn,0);
                    update_stress(m->param,m->var,m->stress,*yy,*dp,*visc,*strain,*pls,*dpls,
                                  m->strain_rate,m->pressure,m->pressure_increment,m->vel,*friction,*state,true);
                    #pragma acc wait
                    for(int e=0;e<ne;++e) {
                        for(int d=0;d<NDIMS;++d) check("thermal trial fixed-strain stress",m->stress[e][d],-3e5);
                        if(NDIMS==2) check("thermal plane-strain out-of-plane stress",(*yy)[e],-3e5);
                    }
                }
                m->param.control.has_thermal_pressurization = thermal_pressurization;
                m->var.old_temperature=nullptr; p.alpha={0};
                f.set_material();
                baseline->restore(m->var);
                m->pressure_increment.assign(nn,-10);
            }

            // A real failed solve must restore history after numerical updates,
            // including rejected yielded trials and the pending pressure input.
            if (alpha==0.6) {
                auto* ntmp=new double_vec(nn,0.);
                auto* etmp=new double_vec(ne,0.);
                auto* volume_n=new double_vec(nn,0.);
                auto* flags=new uint_vec(nn,0);
                auto* normals=new array_t(nbdrytypes,0.);
                m->var.ntmp=ntmp; m->var.etmp=etmp; m->var.volume_n=volume_n;
                m->var.bcflag=flags; m->var.bnormals=normals;
                m->var.tmp_result=&m->tmp_result;
                for(int n=0;n<nn;++n)
                    for(int k=0;k<m->var.support.size(n);++k)
                        (*volume_n)[n]+=m->volume[m->var.support.patch(n)[k]];
                m->param.bc.vbc_val_z1_loading_period=1;
                convert_bc_codes(m->param);
                m->param.bc.vbc_period_x0_time_in_yr={0,1};
                m->param.bc.vbc_period_x1_time_in_yr={0,1};
                m->param.bc.vbc_period_x0_ratio={1,1};
                m->param.bc.vbc_period_x1_ratio={1,1};
                for(int k=0;k<4;++k) {
                    m->var.vbc_vertical_div_x0[k]=m->var.vbc_vertical_div_x1[k]=k/3.;
                    m->var.vbc_vertical_ratio_x0[k]=m->var.vbc_vertical_ratio_x1[k]=1;
                }
                m->param.mesh.xlength=m->param.mesh.ylength=m->param.mesh.zlength=2;
                m->param.control.PT_CFL=0.25;
                m->param.control.PT_Re=14.90188239869415;
                m->param.control.PT_relative_tolerance=0;
                m->param.control.PT_absolute_tolerance=0;
                m->param.control.PT_stagnation_window=0;
                // Enabling diffusion must not turn mechanical trials into
                // physical surface steps, including rejected candidates.
                m->param.control.surface_process_option=1;
                auto* dh=new double_vec(nn,0.125);
                auto* dhacc=new double_vec(nn,0.375);
                m->var.surfinfo.ntop=nn;
                m->var.surfinfo.dh=dh;
                m->var.surfinfo.dhacc=dhacc;
                auto* after=new MechanicalState(ne);
                for(int option : {0,1}) for(bool running : {false,true}) for(int cap : {1,3}) {
                    m->param.control.PT_option=option;
                    m->param.control.PT_use_running_scale=running;
                    m->var.PT_initial_residual_max=0;
                    m->var.PT_skip_scale_update=true;
                    baseline->restore(m->var);
                    for(int n=0;n<nn;++n) for(int d=0;d<NDIMS;++d)
                        m->vel[n][d]=d==0 ? 2*m->coord[n][NDIMS-1] : 0;
                    m->param.control.PT_max_iter=cap;
                    m->var.PT_force_residual_valid=true;
                    const PTResult result=run_physical_step_pt(m->param,m->var);
                    #pragma acc wait
                    check("failed solve status",result.status==PTStatus::max_iterations,1);
                    check("failed solve invalidates diagnostic",!m->var.PT_force_residual_valid,1);
                    check("failed solve iterations",result.iterations,cap);
                    check("failed solve has imbalance",result.residual>0,1);
                    // Both criteria keep a rounding floor; the solve still fails above it.
                    check("rounding floor is finite and positive",std::isfinite(result.threshold) && result.threshold>0,1);
                    check("failed solve stays above its threshold",result.residual>result.threshold,1);
                    check("failed solve retains reference",m->var.PT_initial_residual_max,0);
                    check("failed solve retains remesh exclusion",m->var.PT_skip_scale_update,1);
                    after->capture(m->var);
                    for(int e=0;e<ne;++e) {
                        for(int d=0;d<NSTR;++d) {
                            check("rollback stress exact",after->stress[e][d]==baseline->stress[e][d],1);
                            check("rollback strain exact",after->strain[e][d]==baseline->strain[e][d],1);
                        }
                        check("rollback stressyy exact",after->stressyy[e]==baseline->stressyy[e],1);
                        check("rollback dpressure exact",after->dpressure[e]==baseline->dpressure[e],1);
                        check("rollback viscosity exact",after->viscosity[e]==baseline->viscosity[e],1);
                        check("rollback plstrain exact",after->plstrain[e]==baseline->plstrain[e],1);
                        check("rollback delta_plstrain exact",after->delta_plstrain[e]==baseline->delta_plstrain[e],1);
                        check("rollback dyn_fric_coeff exact",after->dyn_fric_coeff[e]==baseline->dyn_fric_coeff[e],1);
                        check("rollback state_variable exact",after->state_variable[e]==baseline->state_variable[e],1);
                        check("rollback heating power exact",after->shear_heating_rate[e]==baseline->shear_heating_rate[e],1);
                        check("failed PT does not deposit heat",(*pending_heat)[e],17);
                    }
                    for(int n=0;n<nn;++n) {
                        for(int d=0;d<NDIMS;++d)
                            check("rollback velocity exact",m->vel[n][d]==(d==0 ? 2*m->coord[n][NDIMS-1] : 0),1);
                        check("pending pressure retained",m->pressure_increment[n]==-10,1);
                        check("pressure retained",m->pressure[n]==10,1);
                        check("PT leaves surface increment untouched",(*dh)[n],0.125);
                        check("PT leaves accumulated surface change untouched",(*dhacc)[n],0.375);
                    }
                    check("physical time retained",m->var.time==1,1);
                    check("physical dt retained",m->var.dt==0.1,1);
                    check("stress allocation retained",m->var.stress==&m->stress,1);
                    check("strain allocation retained",m->var.strain==strain,1);
                    check("viscosity allocation retained",m->var.viscosity==visc,1);
                }
                delete dh; delete dhacc;
                delete after; delete ntmp; delete etmp; delete volume_n;
                delete flags; delete normals;
            }
            delete baseline; delete heat; delete pending_heat;
            delete m->var.plastic_volume_strain_increment; delete m->var.recoverable_dilation;
        }
    }
}

// The plastic-strain measure stored in history (3D invariant, plane-strain
// half range), computed independently of rheology.cxx.
static double recorded_plastic_increment(const double plastic[3]) {
#ifdef THREED
    const double mean=(plastic[0]+plastic[1]+plastic[2])/3;
    double squared=mean*mean;
    for(int k=0;k<3;++k) squared+=(plastic[k]-mean)*(plastic[k]-mean);
    return std::sqrt(squared/2);
#else
    return 0.5*(std::max(plastic[0],std::max(plastic[1],plastic[2]))-
                std::min(plastic[0],std::min(plastic[1],plastic[2])));
#endif
}

// Pure 2D (two principal stresses, not plane strain): the same invariant of
// the two in-plane components.
static double recorded_plastic_increment_2d(const double plastic[3]) {
    const double mean=(plastic[0]+plastic[1])/2;
    double squared=mean*mean;
    for(int k=0;k<2;++k) squared+=(plastic[k]-mean)*(plastic[k]-mean);
    return std::sqrt(squared/2);
}

// Plastic strain of a principal stress correction under the isotropic compliance of the
// moduli of material 0, K and G (lambda = K - 2G/3).
static void compliance_plastic(const Param& param, const double trial[3], const double result[3],
                               double plastic[3]) {
    const double K=param.mat.bulk_modulus[0], G=param.mat.shear_modulus[0];
    const double volume=(trial[0]+trial[1]+trial[2]-result[0]-result[1]-result[2])/(3*K);
    for(int k=0;k<3;++k) plastic[k]=(trial[k]-result[k]-(K-2*G/3)*volume)/(2*G);
}

// Pure 2D: the in-plane moduli a1 = K + 4G/3 = 35e9 and a2 = K - 2G/3 = 15e9
// of set_mc_material, inverted (determinant a1^2 - a2^2 = 1e21).
static void compliance_plastic_2d(const double trial[3], const double result[3], double plastic[3]) {
    const double d0=trial[0]-result[0], d1=trial[1]-result[1];
    plastic[0]=(35e9*d0-15e9*d1)/1e21;
    plastic[1]=(35e9*d1-15e9*d0)/1e21;
    plastic[2]=0;
}

// Elastic-plastic material with c=100 kPa, phi=30 deg, K=65/3 GPa, G=10 GPa.
static void set_mc_material(MaterialFixture& f, double dilation) {
    auto& p=f.m->param.mat;
    p.bulk_modulus={65e9/3}; p.shear_modulus={1e10};
    p.cohesion0=p.cohesion1={1e5};
    p.friction_angle0=p.friction_angle1={30};
    p.dilation_angle0=p.dilation_angle1={dilation};
    p.tension_max=1e9;
    f.m->param.control.has_hydraulic_diffusion=false;
    for(int e=0;e<f.m->var.nelem;++e) for(int d=0;d<NSTR;++d) f.m->strain_rate[e][d]=0;
    f.div->assign(f.m->var.nelem,0.);
    f.set_material();
}

static void test_shear_heat_work() {
    std::printf("[Accepted viscous and dilatant plastic work]\n");
    {
        MaterialFixture f(MatProps::rh_maxwell, 0.6);
        Fixture& m = *f.m;
        double_vec &power = *new double_vec(m.var.nelem, 0), &pending = *new double_vec(m.var.nelem, 0);
        m.var.shear_heating_rate = &power;
        m.var.pending_shear_heat = &pending;
        m.param.control.has_shear_heating = true;
        m.param.control.use_global_velocity_scaling = true;
        m.var.motion_dt = 0.25*m.var.dt;
        const double zero[3] = {}, shear = 1e6;
        f.set_principal(zero);
        m.pressure_increment.assign(m.var.nnode, 0);
        for (int e = 0; e < m.var.nelem; ++e) m.stress[e][NDIMS] = shear;
        f.update(false);
        ShearHeatReport report;
        accumulate_shear_heat(m.var, report);
        check("positive Maxwell work has no omitted heat", report.omitted_energy, 0);
        for (int e = 0; e < m.var.nelem; ++e) {
            // With no imposed strain, a Maxwell element converts its lost
            // elastic shear energy to heat.
            const double final = m.stress[e][NDIMS];
            const double lost = (shear*shear - final*final)/(2*m.param.mat.shear_modulus[0]);
            check("Maxwell heat follows its GVS strain interval", pending[e]/m.volume[e], lost);
        }
        delete &power; delete &pending;
    }
    {
        const double alpha = 0.6, old_p = 2e5, new_p = 4e5;
        MaterialFixture f(MatProps::rh_ep, alpha);
        set_mc_material(f, 10);
        Fixture& m = *f.m;
        m.param.control.has_hydraulic_diffusion = true;
        m.param.control.has_poroelastic_pressure_feedback = true;
        m.param.control.has_shear_heating = true;
        m.param.mat.failure_pressure_coeff = {1};
        f.set_material();
        double_vec &power = *new double_vec(m.var.nelem, 0), &pending_content = *new double_vec(m.var.nelem, 0);
        m.var.shear_heating_rate = &power;
        m.var.pending_plastic_pore_content = &pending_content;
        const double initial[3] = {-1.8e6, -0.4e6, -1e6};
        f.set_principal(initial);
        m.pressure.assign(m.var.nnode, new_p);
        m.pressure_increment.assign(m.var.nnode, old_p - new_p);
        f.update(false);
        for (int e = 0; e < m.var.nelem; ++e) {
            double final[3] = {m.stress[e][0], m.stress[e][1], (*f.yy)[e]};
#ifdef THREED
            final[2] = m.stress[e][2];
#endif
            double trial[3], plastic[3];
            const double elastic_shift = alpha*(old_p - new_p);
            for (int d = 0; d < 3; ++d) trial[d] = initial[d] + elastic_shift;
            compliance_plastic(m.param, trial, final, plastic);
            const double volume_strain = plastic[0] + plastic[1] + plastic[2];
            check("plastic heat fixture dilates", volume_strain > 1e-7, 1);
            double work = 0.5*(old_p + new_p)*volume_strain;
            for (int d = 0; d < 3; ++d) work += 0.5*(initial[d]+final[d])*plastic[d];
            check("plastic heat fixture dissipates work", work > 0, 1);
            check("dilatant plastic heat uses plastic pressure work", power[e]*m.var.dt, work);
            check("plastic pore content corrects the Biot volume increment",
                  pending_content[e], (1-alpha)*volume_strain);
        }
        double_vec &pending_heat = *new double_vec(m.var.nelem, 1);
        m.var.pending_shear_heat = &pending_heat;
        power[0] = -1;
        ShearHeatReport report;
        accumulate_shear_heat(m.var, report);
        check("negative plastic work deposits no heat", pending_heat[0], 1);
        check("accepted shear heating is nonnegative", power[0], 0);
        check("negative plastic work reports omitted heat", report.omitted_energy, m.var.dt*m.volume[0]);
        delete &power; delete &pending_content; delete &pending_heat;
    }
}

static void check_law_return(MaterialFixture& f, const char* name, const double trial[3],
                             double minimum_history=0, double initial_history=0,
                             bool start_angles=false);

static void test_mohr_coulomb_returns() {
    std::printf("[Mohr-Coulomb returns]\n");
    MaterialFixture f(MatProps::rh_ep, 0);
    Fixture* m=f.m;
    const int ne=m->var.nelem;
    auto& p=m->param.mat;
    auto& stress=m->stress;
    auto &yy=*f.yy, &pls=*f.pls, &dpls=*f.dpls;

    // Independent symmetric-edge states from the two active MC equations and
    // isotropic compliance.
    for(int dilation : {0,30}) {
        set_mc_material(f, dilation);
        for(int edge : {0,1}) for(int orientation=0;orientation<4;++orientation) {
            const double base = edge == 0 ? -1e6 : 1e5;
            const double unique = edge == 0 ? -1e5 : -1.4e5;
            const double lower = edge == 0 ?
                (dilation == 0 ? -949487.1659305394 : -1028287.187078898) :
                (dilation == 0 ? -102564.06460551017 : -145505.28461683675);
            const double upper = edge == 0 ?
                (dilation == 0 ? -201025.66813892123 : -227292.3418550404) :
                (dilation == 0 ? 81282.03230275508 : 66968.29229897956);
            const double target_base = edge == 0 ? lower : upper;
            const double target_unique = edge == 0 ? upper : lower;
            double normal[3]={0,0,0};
            if(orientation<3) normal[orientation]=1;
            else for(int d=0;d<NDIMS;++d) normal[d]=1/std::sqrt(double(NDIMS));
            for(int e=0;e<ne;++e) {
                for(int d=0;d<NDIMS;++d)
                    stress[e][d]=base+(unique-base)*normal[d]*normal[d];
                stress[e][NDIMS]=(unique-base)*normal[0]*normal[1];
#ifdef THREED
                stress[e][4]=(unique-base)*normal[0]*normal[2];
                stress[e][5]=(unique-base)*normal[1]*normal[2];
#endif
                yy[e]=base+(unique-base)*normal[2]*normal[2];
                pls[e]=dpls[e]=0;
            }
            f.update();
            const double edge_trial[3]={base,base,unique};
            const double edge_target[3]={target_base,target_base,target_unique};
            double plastic[3];
            compliance_plastic(m->param,edge_trial,edge_target,plastic);
            const double increment=recorded_plastic_increment(plastic);
            for(int e=0;e<ne;++e) {
                for(int d=0;d<NDIMS;++d)
                    check("MC edge normal stress",stress[e][d],
                        target_base+(target_unique-target_base)*normal[d]*normal[d]);
                check("MC edge shear",stress[e][NDIMS],(target_unique-target_base)*normal[0]*normal[1]);
#ifdef THREED
                check("MC edge rotated xz",stress[e][4],(target_unique-target_base)*normal[0]*normal[2]);
                check("MC edge rotated yz",stress[e][5],(target_unique-target_base)*normal[1]*normal[2]);
#else
                check("MC edge plane-strain yy",yy[e],target_base+(target_unique-target_base)*normal[2]*normal[2]);
#endif
                check("MC edge plastic history",pls[e],increment);
                check("MC edge plastic increment",dpls[e],increment);
            }
        }
    }

    // The elastic trial exceeds c/tan(phi), but its admissible associated
    // shear return lies below it; no tensile flow.
    {
        set_mc_material(f, 30);
        const double trial[3]={169e3,185e3,200e3};
        const double target[3]={165347.65655963385,170585.93935780309,170585.93935780309};
        double plastic[3];
        compliance_plastic(m->param,trial,target,plastic);
        const double increment=recorded_plastic_increment(plastic);
        f.set_principal(trial);
        f.update();
        for(int e=0;e<ne;++e) {
            for(int d=0;d<NDIMS;++d) check("shear return before the tensile cap",stress[e][d],target[d]);
            for(int d=NDIMS;d<NSTR;++d) check("uncut shear has no rotation",stress[e][d],0);
            check("uncut shear plastic history",pls[e],increment);
            check("uncut shear plastic increment",dpls[e],increment);
#ifndef THREED
            check("uncut shear yy",yy[e],target[2]);
#endif
        }
    }

    // Reconstruct trial stresses from prescribed plastic flow and final
    // stresses on yield, then rebuild strength from the stored history and
    // check a second, unloaded constitutive update.
    for(double slope : {-5e8,2e9}) for(int dilation : {0,30}) {
        p.pls0={0}; p.pls1={1e-4};
        set_mc_material(f, dilation);
        p.cohesion1={1e5+slope*1e-4};
        f.set_material();
        check("MC nonzero cohesion slope",m->var.mat->strength_here(0,0).dcohesion,slope);
        const double psi=dilation==0 ? 1. : 3.;
        // face=0 is a single face; 1/2 repeat the low/high stress.
        for(int face=0;face<3;++face) for(double ratio : {1.,2.}) {
            if(face==0 && ratio!=1) continue;
            const double first=1e-6, second=ratio*first;
            double plastic[3]={-first,0,psi*first};
            if(face==1) { plastic[1]=-second; plastic[2]=psi*(first+second); }
            if(face==2) { plastic[0]=-(first+second); plastic[1]=psi*second; }
            const double increment=recorded_plastic_increment(plastic);
            const double strength=2*std::sqrt(3.)*(1e5+slope*increment);
            double target[3]={3*(-2e5)-strength,0,-2e5};
            target[1]=face==1 ? target[0] : face==2 ? target[2] : 0.5*(target[0]+target[2]);
            const double volume=plastic[0]+plastic[1]+plastic[2];
            double trial[3];
            for(int k=0;k<3;++k) trial[k]=target[k]+2e10*plastic[k]+15e9*volume;
            f.set_principal(trial);
            f.update();
            for(int e=0;e<ne;++e) {
                for(int d=0;d<NDIMS;++d)
                    check("MC tangent normal stress",stress[e][d],target[d]);
                for(int d=NDIMS;d<NSTR;++d) check("MC tangent has no rotation",stress[e][d],0);
#ifndef THREED
                check("MC tangent plane-strain yy",yy[e],target[2]);
#endif
                check("MC tangent plastic history",pls[e],increment);
                check("MC tangent plastic increment",dpls[e],increment);
                check("MC tangent stays in linear strength range",pls[e]<1e-4,1);
            }
            const auto stored=m->var.mat->strength_here(0,pls[0]);
            const double new_amc=stored.strength.amc,new_phi=stored.strength.anphi;
            const double high=NDIMS==2 ? yy[0] : stress[0][2];
            check("MC stored history reproduces yield",stress[0][0]-new_phi*high+new_amc,0);
            f.update();
            for(int e=0;e<ne;++e) {
                for(int d=0;d<NDIMS;++d)
                    check("MC unloaded stress stays on yield",stress[e][d],target[d]);
#ifndef THREED
                check("MC unloaded plane-strain yy",yy[e],target[2]);
#endif
                check("MC unloaded plastic history",pls[e],increment);
                check("MC unloaded plastic increment",dpls[e],0);
            }
        }
    }

#ifndef THREED
    // Plane-strain trials at and on either side of the tensile cap 0. While the
    // uncut-trial edge return stays below the cap, zero-dilation shear flow
    // conserves trace: p1 = p2 = (trace + 2c*sqrt(3))/5, p0 = 3*p2 - 2c*sqrt(3).
    // Above it the cap is active; check_law_return checks those by properties.
    p.pls0={0}; p.pls1={1};
    set_mc_material(f, 0);
    p.tension_max=0;
    f.set_material();
    const double cases[][3]={{-1e6,2e6,2e6},{-1e6,-1e4,2e6},
        {-1e6,-1e4,0},{-1e6,-1e4,-1e-6},{-1e6,-1e4,1e-6}};
    for(const auto& trial : cases) {
        check_law_return(f,"plane-strain tension",trial);
        const double upper=(trial[0]+trial[1]+trial[2]+2e5*std::sqrt(3.))/5;
        if(upper>0) continue;
        for(int e=0;e<ne;++e) {
            check("MC uncut edge below the cap xx",stress[e][0],3*upper-2e5*std::sqrt(3.));
            check("MC uncut edge below the cap zz",stress[e][1],upper);
            check("MC uncut edge below the cap yy",yy[e],upper);
        }
    }
#endif
}

// Properties of any accepted return from a principal trial with no plastic
// history, checked against the law at the stored history: inside the shear
// surface and tensile cap and on one of them, principal order kept, history
// equal to the measure of the plastic strain implied by isotropic compliance,
// and no change from a second, unloaded update. With start_angles (option 0
// with friction or dilation weakening and constant cohesion) the strength is
// the one at the initial history instead, and a second update may yield again.
// Whether plastic is a nonnegative combination of the flows of the surfaces
// active at result: shear faces (low, high) with flow -e_low + Npsi*e_high,
// and tensile caps with flow e_k. In principal space three flows suffice.
// nd = 2 (pure 2D) has the one face (0,1) and caps on p0, p1.
static bool in_active_flow_cone(const double result[3], const double plastic[3],
                                double amc, double anphi, double anpsi, double cap,
                                double scale, int nd=3) {
    double flows[6][3];
    int n=0;
    const int faces[3][2]={{0,2},{1,2},{0,1}};
    const double tol=1e-9*scale;
    for(int i=nd==3 ? 0 : 2;i<3;++i) {
        const auto& face=faces[i];
        if(std::fabs(result[face[0]]-anphi*result[face[1]]+amc)<=tol) {
            double* m=flows[n++];
            m[0]=m[1]=m[2]=0; m[face[0]]=-1; m[face[1]]=anpsi;
        }
    }
    for(int k=0;k<nd;++k)
        if(result[k]>=cap-tol) {
            double* m=flows[n++];
            m[0]=m[1]=m[2]=0; m[k]=1;
        }
    const auto dot=[](const double* a, const double* b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; };
    const double size=std::sqrt(dot(plastic,plastic));
    if(size==0) return true;
    for(int mask=1;mask<(1<<n);++mask) {
        int idx[3], k=0;
        for(int i=0;i<n && k<=3;++i) if(mask>>i&1) { if(k<3) idx[k]=i; ++k; }
        if(k>3) continue;
        // Least squares on the chosen flows: normal equations, Gaussian elimination.
        double a[3][4];
        for(int i=0;i<k;++i) {
            for(int j=0;j<k;++j) a[i][j]=dot(flows[idx[i]],flows[idx[j]]);
            a[i][k]=dot(flows[idx[i]],plastic);
        }
        bool singular=false;
        for(int c=0;c<k && !singular;++c) {
            int pivot=c;
            for(int r=c+1;r<k;++r) if(std::fabs(a[r][c])>std::fabs(a[pivot][c])) pivot=r;
            if(std::fabs(a[pivot][c])<=1e-12) { singular=true; break; }
            for(int j=0;j<=k;++j) std::swap(a[c][j],a[pivot][j]);
            for(int r=0;r<k;++r) if(r!=c) {
                const double factor=a[r][c]/a[c][c];
                for(int j=c;j<=k;++j) a[r][j]-=factor*a[c][j];
            }
        }
        if(singular) continue;
        double x[3], residual[3]={plastic[0],plastic[1],plastic[2]}, largest=0;
        for(int i=0;i<k;++i) { x[i]=a[i][k]/a[i][i]; largest=std::max(largest,std::fabs(x[i])); }
        bool nonnegative=true;
        for(int i=0;i<k;++i) {
            nonnegative=nonnegative && x[i]>=-1e-9*largest;
            for(int d=0;d<3;++d) residual[d]-=x[i]*flows[idx[i]][d];
        }
        if(nonnegative && std::sqrt(dot(residual,residual))<=1e-6*size) return true;
    }
    return false;
}

static void check_law_return(MaterialFixture& f, const char* name, const double trial[3],
                             double minimum_history, double initial_history,
                             bool start_angles) {
    const auto flag=[name](const char* property, bool ok) {
        char what[256];
        std::snprintf(what,sizeof what,"%s: %s",name,property);
        check(what,ok,1);
    };
    auto& stress=f.m->stress;
    // Pure 2D has two principal stresses, from the in-plane tensor.
    const int nd=NDIMS==2 && !f.m->param.mat.is_plane_strain ? 2 : 3;
    const auto principal=[&](double r[3]) {
        if(nd==2) {
            const double mean=0.5*(stress[0][0]+stress[0][1]);
            const double radius=std::hypot(0.5*(stress[0][0]-stress[0][1]),stress[0][2]);
            r[0]=mean-radius; r[1]=mean+radius; r[2]=0;
            return;
        }
        r[0]=stress[0][0]; r[1]=stress[0][1]; r[2]=NDIMS==2 ? (*f.yy)[0] : stress[0][2];
    };
    f.set_principal(trial);
    for(int e=0;e<f.m->var.nelem;++e) (*f.pls)[e]=initial_history;
    f.update();
    double result[3];
    principal(result);
    double plastic[3];
    if(nd==2) compliance_plastic_2d(trial,result,plastic);
    else compliance_plastic(f.m->param,trial,result,plastic);
    const double recorded=nd==2 ? recorded_plastic_increment_2d(plastic)
                                : recorded_plastic_increment(plastic);
    const double history=(*f.pls)[0];
    const auto props=f.m->var.mat->strength_here(0,start_angles ? initial_history : history);
    const double amc=props.strength.amc,anphi=props.strength.anphi,anpsi=props.strength.anpsi,cap=props.strength.ten_max;
    double scale=std::fabs(amc);
    for(int k=0;k<nd;++k) scale=std::max(scale,std::fabs(result[k]));
    const double shear=result[0]-anphi*result[nd-1]+amc, tension=cap-result[nd-1];
    bool ordered=true;
    for(int k=0;k+1<nd;++k) ordered=ordered && result[k]<=result[k+1]+1e-9*scale;
    flag("principal order kept",ordered);
    flag("inside the shear surface",shear>=-1e-9*scale);
    flag("inside the tensile cap",tension>=-1e-9*scale);
    flag("on the composite surface",std::min(shear,tension)<=1e-9*scale);
    const double increment=(*f.dpls)[0];
    flag("history is the initial history plus the increment",history==initial_history+increment);
    flag("increment is the recorded plastic strain",std::fabs(increment-recorded)<=1e-6*recorded);
    flag("history reaches the expected range",history>=minimum_history);
    flag("plastic strain in the cone of active flows",
         in_active_flow_cone(result,plastic,amc,anphi,anpsi,cap,scale,nd));
    const double size=std::sqrt(plastic[0]*plastic[0]+plastic[1]*plastic[1]+plastic[2]*plastic[2]);
    flag("nonnegative plastic work",
         result[0]*plastic[0]+result[1]*plastic[1]+result[2]*plastic[2]>=-1e-9*scale*size);
    if(start_angles) return;
    f.update();
    double again[3];
    principal(again);
    for(int k=0;k<nd;++k) flag("unloaded stress unchanged",std::fabs(again[k]-result[k])<=1e-9*scale);
    flag("unloaded increment is zero",(*f.dpls)[0]<=1e-12*increment);
}

// Cohesion that jumps at one plastic strain (pls0 = pls1), for a trial whose return
// at 1e5 Pa records inc: a drop to 1e4 at 1e-5 (the return goes on past it), and a
// drop and a rise between 1e4 and 1e5 at inc itself, where the return lands on the
// jump. The strength there is the next piece's: past the drop, on the stronger side
// of the rise with the increment inc.
static void check_cohesion_jumps(MaterialFixture& f, const char* prefix, const double trial[3]) {
    auto& p=f.m->param.mat;
    char name[128];
    set_mc_material(f, 0);
    f.set_principal(trial);
    for(int e=0;e<f.m->var.nelem;++e) (*f.pls)[e]=0;
    f.update();
    const double inc=(*f.dpls)[0];
    p.pls0=p.pls1={1e-5};
    p.cohesion1={1e4};
    f.set_material();
    std::snprintf(name,sizeof name,"%scohesion drop at one plastic strain",prefix);
    check_law_return(f,name,trial,1e-5);
    p.pls0=p.pls1={inc};
    f.set_material();
    std::snprintf(name,sizeof name,"%scohesion drop where the return lands",prefix);
    check_law_return(f,name,trial,inc);
    p.cohesion0={1e4}; p.cohesion1={1e5};
    f.set_material();
    std::snprintf(name,sizeof name,"%scohesion rise where the return lands",prefix);
    check_law_return(f,name,trial,inc);
    std::snprintf(name,sizeof name,"%scohesion rise where the return lands: history",prefix);
    check(name,(*f.pls)[0],inc);
}

// Two materials of the Mohr-Coulomb test material, mixed 1:1 in every element.
static void mix_two_materials(MaterialFixture& f, bool pure_2d) {
    auto& p=f.m->param.mat;
    if(pure_2d) p.is_plane_strain=false;
    set_mc_material(f, 0);
    // The strength tests use alpha = 0. Porous tests supply their own pore fractions.
    f.m->param.ic.porosity = {0., 0.};
    p.nmat=2;
    for(auto* v : {&p.rho0,&p.alpha,&p.bulk_modulus,&p.shear_modulus,
                   &p.visc_exponent,&p.visc_coefficient,&p.visc_activation_energy,
                   &p.visc_activation_volume,&p.biot_coeff,&p.heat_capacity,&p.therm_cond,
                   &p.friction_angle0,&p.friction_angle1,
                   &p.dilation_angle0,&p.dilation_angle1})
        v->resize(2,v->front());
    for(auto& marks : f.m->markers) marks={1,1};
}

// Different values in both rows expose swapped slots and a stale partial refresh.
static void test_material_cache() {
    MaterialFixture f(MatProps::rh_ep, 0);
    mix_two_materials(f, false);
    auto& m = *f.m;
    auto& p = m.param.mat;
    p.bulk_modulus = {4e9, 12e9};
    p.shear_modulus = {3e9, 6e9};
    p.fluid_bulk_modulus = 2e9;
    p.biot_coeff = {.5, 1};
    p.failure_pressure_coeff = {.75, 1};
    p.heat_capacity = {800, 1200};
    p.therm_cond = {2, 8};
    m.param.ic.porosity = {.125, .375};
    m.markers[0] = {2, 0};
    f.set_material();
    auto *mat = m.var.mat;
    const int_vec changed{1};
    for (int pass = 0; pass < 2; ++pass) {
        if (pass) {
            m.markers[1] = {0, 2};
            check("one changed marker row", mat->refresh_elem_cache(&changed), 1);
        }
        check("unchanged material weights", mat->refresh_elem_cache(), 0);
        double values[2][8];
        #pragma acc parallel loop copyout(values[0:2][0:8])
        for (int e = 0; e < 2; ++e) {
            values[e][0] = mat->bulkm(e)/1e9;
            values[e][1] = mat->shearm(e)/1e9;
            values[e][2] = mat->existing_biot(e);
            values[e][3] = mat->failure_pressure_coeff(e);
            values[e][4] = mat->phi0(e);
            values[e][5] = mat->beta_fluid()*1e9;
            values[e][6] = mat->cp(e);
            values[e][7] = mat->k(e);
        }
        // Reference from the coupled equations in spherical_mixture().
        // Neither the Voigt nor Reuss limits solve both residuals.
        const double expected[][8] = {{4, 3, .5, .75, .125, .5, 800, 2},
                                        {6.82897656020234, 4.24744645766738, .676811035012646, .875, .25, .5, 1000, 5},
                                        {12, 6, 1, 1, .375, .5, 1200, 8}};
        for (int j = 0; j < 8; ++j) {
            check("untouched material row", values[0][j], expected[0][j]);
            check("mixed then replaced material row", values[1][j], expected[pass+1][j]);
        }
    }
}

static void test_mixture_tangents() {
    MaterialFixture f(MatProps::rh_elastic, 0.);
    mix_two_materials(f, false);
    auto& m = *f.m;
    auto& p = m.param.mat;
    m.param.control.has_hydraulic_diffusion = true;
    p.bulk_modulus = {40e9, 10e9};
    p.biot_coeff = {.2, .8};
    p.grain_compressibility = {1./50e9, 1./50e9};
    p.rho0 = {2000, 3000};
    p.heat_capacity = {800, 1200};
    p.alpha = {1.e-5, 2.e-5};
    m.param.ic.porosity = {.1, .1};
    f.set_material();
    auto *mat = m.var.mat;
    check("unjacketed strain per unit grain strain", (1-mat->alpha_biot(0))*50e9/mat->bulkm(0), 1.);
    check("reference solid capacity", 2500*mat->specific_heat(0,273.), 2.6e6);
    const double heat = 1e3*(1-27e-5)*800 + 1.5e3*(1-54e-5)*1200;
    check("hot solid capacity", mat->rho(0)*mat->cp(0), heat);
    p.grain_compressibility[1] = 1./25e9;
    p.biot_coeff[1] = .6;
    m.param.ic.porosity[1] = .3;
    p.fluid_bulk_modulus = 2e9;
    f.set_material();
    mat = m.var.mat;
    const double s = hydraulic_inverse_biot_modulus(*mat,0,mat->phi0(0));
    // With equal shear moduli the bulk polarization is known exactly.
    const double l = 4.*10/3, v = (10+l)/(50+2*l);
    const double a = .2*v+.6*(1-v), k = 40*v+10*(1-v);
    check("storage per GPa", s*1.e9, .2/2+(a-.2)*(1-a)/k);
    m.markers[0] = {0, 2};
    const int_vec changed{0};
    mat->refresh_elem_cache(&changed);
    check("pure grain after refresh", mat->beta_mineral(0)*1.e9, 1./25);
    check("pure heat after refresh", mat->cp(0), 1200);
}

// A fully intact mixture has no initial porosity from which to infer the
// opening slope. The two calibrated endpoints give slopes 2 and 4.
static void test_mixed_opening_tangent() {
    MaterialFixture f(MatProps::rh_elastic, 0.);
    mix_two_materials(f, false);
    auto &m = *f.m;
    auto &p = m.param.mat;
    m.param.control.fluid_mass_option = 1;
    m.param.control.porosity_evolution_option = 2;
    p.bulk_modulus = {20e9,20e9};
    p.shear_modulus = {15e9,15e9};
    p.grain_compressibility = {1./20e9,1./20e9};
    p.failure_pressure_coeff = {1.,1.};
    p.frames = {{20e9,15e9,1.},{20e9,15e9,.5}};
    double_vec opened(m.var.nelem*NODES_PER_ELEM,0.);
    m.var.new_porosity_at_vertex = &opened;
    f.set_material();
    const auto *mat = m.var.mat;
    const double phi = .1;
    const auto frame = mat->elastic_frame(0,0,phi);
    const double solid = (.9*.9+.8*.8)/2;
    check("opening volume sets mixed Biot", frame.coupling, 1-solid);
    check("opening pressure sets mixed bulk modulus", frame.bulk/20e9, solid);
    check("opening slope sets mixed shear modulus", frame.shear/15e9, .85*.85);
    m.var.new_porosity_at_vertex = nullptr;
}

// Exercise the production frame without time splitting. Follow an e,p
// rectangle at zero shear, then compare the two e,Q derivatives of the
// pressure potential, Q = D:D. Use GPa units in the numerical integrals.
static void test_mixture_energy() {
    MaterialFixture f(MatProps::rh_elastic,0.);
    mix_two_materials(f,false);
    auto &m = *f.m;
    auto &p = m.param.mat;
    m.param.control.has_hydraulic_diffusion = true;
    m.param.control.fluid_mass_option = 1;
    m.param.ic.porosity = {.2,.2};
    p.bulk_modulus = {32e9,16e9};
    p.shear_modulus = {24e9,12e9};
    p.biot_coeff = {.36,.36};
    p.grain_compressibility = {1./50e9,1./25e9};
    p.frames = {{50e9,37.5e9,1.},{25e9,18.75e9,1.}};
    f.set_material();
    const auto *mat = m.var.mat;
    double bulk, shear, pressure;
    #pragma acc serial copyout(bulk,shear,pressure)
    {
        const auto ref = mat->elastic_frame(0,0,0);
        bulk = ref.bulk;
        shear = ref.shear;
        pressure = mat->beta_mineral(0);
    }
    check("spherical equal-volume K",bulk/1e9,std::sqrt(32.*16));
    check("spherical equal-volume G",shear/1e9,std::sqrt(24.*12));
    check("grain compliance from pressure work",bulk*pressure,.64);
    const double beta = pressure*1e9, e = -.001, pmax = .01;
    const auto frame = [mat](double x) { return mat->elastic_frame(0,x,0); };
    const double nodes[] = {-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526};
    const double weights[] = {.3478548451374539,.6521451548625461,.6521451548625461,.3478548451374539};
    double residual = 0;
    for (int i=0; i<4; ++i) {
        const double u = .5*(1+nodes[i]);
        const double dk = (frame(u*e).bulk-frame(u*e+beta*pmax).bulk)/1e9;
        const double da = frame(e+u*beta*pmax).coupling-frame(u*beta*pmax).coupling;
        residual += .5*weights[i]*(e*dk-pmax*da);
    }
    check("closed pressure path in MPa",residual*1e3,0.);
    const double h = 1.e-5;
    const auto state = frame(e);
    const auto left = frame(e-h), right = frame(e+h);
    const double work = ((1-state.phi)-state.bulk*pressure)*state.shear_slope;
    check("shear and volume work",work/state.shear,
          (right.shear-left.shear)/(2*h*state.shear));
    check("pressure and volume work",state.coupling,
          (std::exp(h)*right.phi-std::exp(-h)*left.phi)/(2*h));
    check("inverse storage on remap",mat->pore_coordinate(0,state.phi),e);

    // Different rigidity endpoints give a non-unit change of coordinate.
    p.bulk_modulus[1] = 18e9;
    p.shear_modulus[1] = 13.5e9;
    p.biot_coeff[1] = .64;
    p.grain_compressibility[1] = 1./50e9;
    p.frames[1] = {50e9,37.5e9,.5};
    f.set_material();
    mat = m.var.mat;
    const double old = .5*(mat->material_state(0,e).phi+mat->material_state(1,e).phi);
    const double converted = mat->legacy_pore_coordinate(0,e,true);
    check("legacy coordinate preserves pore volume",mat->host_state(0,converted).phi,old);
    check("rescaled pore tangent",mat->host_state(0,0).coupling,
          (std::exp(h)*mat->host_state(0,h).phi-std::exp(-h)*mat->host_state(0,-h).phi)/(2*h));
}

// Two materials mixed 1:1 whose cohesions jump the other way: the mean rises from
// 4e5 to 6.5e5 Pa at 1e-5 and falls to 3.25e5 Pa at 1.4e-5, at once or over
// [1.1e-5, 1.4e-5], for a trial whose return records more than 1.4e-5 at the residual
// strength. No increment records itself at the rise; the return lies past the fall.
static void check_mixed_cohesions(const char* prefix, const double trial[3], bool pure_2d) {
    MaterialFixture f(MatProps::rh_ep, 0);
    auto& p=f.m->param.mat;
    mix_two_materials(f, pure_2d);
    char name[128];
    for(double fall : {1.4e-5,1.1e-5}) {
        p.pls0={1e-5,fall}; p.pls1={1e-5,1.4e-5};
        p.cohesion0={5e4,7.5e5}; p.cohesion1={5.5e5,1e5};
        f.set_material();
        std::snprintf(name,sizeof name,"%smixed cohesions that rise and then fall%s",prefix,
                      fall<1.4e-5 ? " over a range" : "");
        check_law_return(f,name,trial,1.4e-5);
    }
}

// g = recorded - delta can turn along a piece. With option 1, friction follows the increment.
// Two materials mixed 1:1: past a cohesion jump at 1.04e-6, one hardens from 3e5 to 2.1e6 Pa
// while its friction falls from 40 to 0 deg by 8.79e-6. For the trial rise, g is below 0 at
// both ends of that piece and above 0 between, where the return lies. Past a jump of one from
// 5e3 to 1e5 Pa at 1e-9, the other hardens from 1.59e5 to 1.84214e6 Pa while its friction
// falls from 58 to 26 deg by 1.2e-8: the trial rise yields only from 8.72e-9 to 1.10e-8, not
// at the ends of that piece nor where a golden-section search starts, and the return lies
// there. For ten times the trial rise, past a jump of one from 5e4 to 1e6 Pa, both at 44 deg,
// the other hardens from 1.62952e6 to 1.841807e7 Pa while its friction falls to 12 deg by
// 3e-8: the trial yields only from 2.38e-8 to 2.71e-8, where cohesion and friction nearly
// cancel in its yield function. Both soften friction from 40 to 15 deg and cohesion from 1.5e6
// to 5e5 Pa over 1e-4: for the trial dip, g is above 0 at both ends and below 0 between, and
// the return is its first root. With K = 48.18e9 Pa, a cap of 1.098e6 Pa and dilation, past a
// jump of one from 17e3 to 842e3 Pa at 6.694e-5, the other softens from 1.998e6 to 9.4e4 Pa
// while its friction rises from 22.75 to 34.33 deg and its dilation falls from 18.59 to
// 2.48 deg by 1.511e-4 (3D): for the trial apex, the return goes from two faces and the cap to
// two faces, all three faces and back; g is below 0 at both ends of that piece and above 0
// between, and the return lies at the apex of the faces. With either option, g turns where the
// return moves from a face to an edge (3D and plane strain): past a cohesion rise from 6.5e5
// to 7.5e5 Pa at 5.2e-6, the other material falls from 7.5e5 Pa at 4.94e10 Pa per unit plastic
// strain to 1.7e-5 or 2e-5. For the trial edge, g rises above 0 on the face, falls to 0 on the
// edge and rises again, above 0 at 2e-5.
static void check_turning_returns(const char* prefix, const double rise[3], const double dip[3],
                                  const double edge[3], bool pure_2d) {
    MaterialFixture f(MatProps::rh_ep, 0);
    auto& p=f.m->param.mat;
    mix_two_materials(f, pure_2d);
    // The return lies on the piece from start to end.
    const auto check_on_piece=[&](const char* what, const double trial[3], double start, double end) {
        char name[128];
        std::snprintf(name,sizeof name,"%s%s",prefix,what);
        check_law_return(f,name,trial,start);
        std::snprintf(name,sizeof name,"%s%s: on that piece",prefix,what);
        check(name,(*f.pls)[0]<end,1);
    };
    if(return_mapping_option==1) {
        p.pls0={1.04e-6,1.04e-6}; p.pls1={1.04e-6,8.79e-6};
        p.cohesion0={5e4,3e5}; p.cohesion1={3e5,2.1e6};
        p.friction_angle0={40,40}; p.friction_angle1={40,0};
        f.set_material();
        check_on_piece("return where g rises above 0 past a jump",rise,1.04e-6,8.79e-6);
        p.pls0={1e-9,1e-9}; p.pls1={1e-9,1.2e-8};
        p.cohesion0={5e3,1.59e5}; p.cohesion1={1e5,1.84214e6};
        p.friction_angle0={30,58}; p.friction_angle1={30,26};
        f.set_material();
        check_on_piece("return where the trial yields again within a piece",rise,1e-9,1.2e-8);
        const double strong[3]={10*rise[0],10*rise[1],10*rise[2]};
        p.pls1={1e-9,3e-8};
        p.cohesion0={5e4,1.62952e6}; p.cohesion1={1e6,1.841807e7};
        p.friction_angle0={44,44}; p.friction_angle1={44,12};
        f.set_material();
        check_on_piece("return where cohesion and friction nearly cancel",strong,1e-9,3e-8);
        p.pls0={0,0}; p.pls1={1e-4,1e-4};
        p.cohesion0={1.5e6,1.5e6}; p.cohesion1={5e5,5e5};
        p.friction_angle0={40,40}; p.friction_angle1={15,15};
        f.set_material();
        check_on_piece("first root where g dips below 0",dip,0,1e-4);
#ifdef THREED
        {
            const auto mixed=p;
            const double start=6.694e-5, end=1.511e-4, apex[3]={-1.373e6,3.531e6,3.801e6};
            p.bulk_modulus={48.18e9,48.18e9}; p.tension_max=1.098e6;
            p.pls0={start,start}; p.pls1={start,end};
            p.cohesion0={17e3,1998e3}; p.cohesion1={842e3,94e3};
            p.friction_angle0={22.75,22.75}; p.friction_angle1={22.75,34.33};
            p.dilation_angle0={2.48,18.59}; p.dilation_angle1={2.48,2.48};
            f.set_material();
            check_on_piece("return where the active set changes and comes back",apex,start,end);
            p=mixed;
        }
#endif
    }
    if(!edge) return;
    for(double end : {1.7e-5,2e-5}) {
        p.pls0={5.2e-6,5.2e-6}; p.pls1={5.2e-6,end};
        p.cohesion0={6.5e5,7.5e5}; p.cohesion1={7.5e5,7.5e5-4.94e10*(end-5.2e-6)};
        p.friction_angle0=p.friction_angle1={30,30};
        f.set_material();
        char what[96];
        std::snprintf(what,sizeof what,"first root where g turns at an edge, to %g",end);
        check_on_piece(what,edge,5.2e-6,end);
    }
}

#ifndef THREED
// Pure 2D (not plane strain): the single-face return softens by exactly the
// increment it stores, so the strength rebuilt from history keeps it on yield.
static void test_pure_2d_softening_return() {
    std::printf("[Pure 2D Mohr-Coulomb softening return]\n");
    MaterialFixture f(MatProps::rh_ep, 0);
    auto& p=f.m->param.mat;
    p.is_plane_strain=false;
    for(int dilation : {0,30}) {
        p.pls0={0}; p.pls1={1e-4};
        set_mc_material(f, dilation);
        p.cohesion1={1e5-5e8*1e-4};
        f.set_material();
        const double trial[3]={-1e6,-1e5,0};
        f.set_principal(trial);
        f.update();
        auto& stress=f.m->stress;
        const double history=(*f.pls)[0];
        const auto props=f.m->var.mat->strength_here(0,history);
        const double amc=props.strength.amc,anphi=props.strength.anphi;
        const double low=0.5*(stress[0][0]+stress[0][1])-std::hypot(0.5*(stress[0][0]-stress[0][1]),stress[0][2]);
        const double high=stress[0][0]+stress[0][1]-low;
        check("pure 2D softening stays in the linear range",history>0 && history<1e-4,1);
        check("pure 2D history is the increment",history,(*f.dpls)[0]);
        check("pure 2D stored history reproduces yield",(low-anphi*high+amc)/amc,0);
    }
}

// Pure 2D returns the closed form cannot give, checked by the properties of
// check_law_return: softening past the segment (also from a history one ulp
// short of the breakpoint), friction and dilation softening within the step,
// and tension at the cap, its corner with the shear face and the cap-cap corner.
static void test_pure_2d_law_returns() {
    std::printf("[Pure 2D Mohr-Coulomb returns over the strength law]\n");
    MaterialFixture f(MatProps::rh_ep, 0);
    auto& p=f.m->param.mat;
    p.is_plane_strain=false;
    const double face[3]={-1e6,-1e5,0};
    for(int dilation : {0,30}) {
        p.pls0={0}; p.pls1={1e-8};
        set_mc_material(f, dilation);
        p.cohesion1={9e4};
        f.set_material();
        check_law_return(f,"pure 2D softening past the segment",face,1e-8);
    }
    p.pls0={0}; p.pls1={0.0009287493630057339};
    set_mc_material(f, 0);
    p.cohesion1={9e4};
    f.set_material();
    const double deep[3]={-1e8,-1e7,0};
    check_law_return(f,"pure 2D softening past the segment from nonzero history",deep,
                     p.pls1[0],0.0003829357836281204);
    const double far[3]={-6e6,-1e6,0};
    check_cohesion_jumps(f,"pure 2D ",far);
    check_mixed_cohesions("pure 2D ",far,true);
    const double dip[3]={-7e6,-1e5,0};
    check_turning_returns("pure 2D ",far,dip,nullptr,true);
    p.pls0={0}; p.pls1={1e-5};
    set_mc_material(f, 10);
    p.friction_angle1={20}; p.dilation_angle1={0};
    f.set_material();
    check_law_return(f,"pure 2D friction and dilation soften within the step",face,0,0,
                     return_mapping_option==0);
    // Tensile cap at zero: tension, the face-cap corner and the cap-cap corner.
    for(int dilation : {0,30}) {
        p.pls0={1}; p.pls1={2};
        set_mc_material(f, dilation);
        p.tension_max=0;
        f.set_material();
        const double tension[][3]={{-1e5,3e5,0},{-1e6,3e5,0},{-3e5,3e5,0},{2e5,3e5,0}};
        for(const auto& trial : tension) check_law_return(f,"pure 2D tensile return",trial);
        check("pure 2D biaxial tension returns to the cap corner",
              std::fabs(f.m->stress[0][0])<=1e-9*3e5 && std::fabs(f.m->stress[0][1])<=1e-9*3e5,1);
    }
    // The default cap c/tan(phi) meets the face at p0 = p1 = c*sqrt(3).
    set_mc_material(f, 0);
    const double hydrostatic[3]={3e5,3.2e5,0};
    check_law_return(f,"pure 2D face-cap apex",hydrostatic);
    for(int d=0;d<2;++d) check("pure 2D apex stress",f.m->stress[0][d],1e5*std::sqrt(3.));
}
#endif

// Returns the closed form cannot give: a cohesion drop faster than elastic
// unloading, friction and dilation softening within the step, and (3D) the
// tensile edge, apex and tension-shear corners.
static void test_mohr_coulomb_law_returns() {
    std::printf("[Mohr-Coulomb returns over the strength law]\n");
    MaterialFixture f(MatProps::rh_ep, 0);
    auto& p=f.m->param.mat;
    const double edge[3]={-1e6,-1e6,-1e5}, face[3]={-1e6,-5e5,-1e5};
    // Cohesion drops 1e5 -> 9e4 over 1e-8: the return reaches the residual strength.
    for(int dilation : {0,30}) {
        p.pls0={0}; p.pls1={1e-8};
        set_mc_material(f, dilation);
        p.cohesion1={9e4};
        f.set_material();
        check_law_return(f,"softening past the segment, edge",edge,1e-8);
        check_law_return(f,"softening past the segment, face",face,1e-8);
    }
    // Nonzero initial history whose pls + (pls1 - pls) rounds one ulp below
    // pls1: the search must still cross the breakpoint to the residual root.
    p.pls0={0}; p.pls1={0.0009287493630057339};
    set_mc_material(f, 0);
    p.cohesion1={9e4};
    f.set_material();
    const double deep[3]={-1e8,-1e8,-1e7};
    check_law_return(f,"softening past the segment from nonzero history",deep,
                     p.pls1[0],0.0003829357836281204);
    const double far[3]={-6e6,-2e6,-1e6};
    check_cohesion_jumps(f,"",far);
    check_mixed_cohesions("",far,false);
    const double dip[3]={-7e6,-3e6,-1e5}, near_edge[3]={-6e6,-5.8e6,-1e6};
    check_turning_returns("",far,dip,near_edge,false);
    // Friction 30 -> 20 deg and dilation 10 -> 0 deg over 1e-5: the step
    // ends inside the segment with strength and flow of the stored history
    // (option 1) or of the start of the step (option 0).
    p.pls0={0}; p.pls1={1e-5};
    set_mc_material(f, 10);
    p.friction_angle1={20}; p.dilation_angle1={0};
    f.set_material();
    const bool start_angles=return_mapping_option==0;
    check_law_return(f,"friction and dilation soften within the step",face,0,0,start_angles);
    check_law_return(f,"friction and dilation soften within the step, edge",edge,0,0,
                     start_angles);
    // Tension past the cap 0 with an endpoint friction angle 1e-8 deg away
    // from constant: the two returns differ by O(1e-8), not by a jump.
    for(int type=0;type<2;++type) {
        const double phi=type==0 ? 30 : 10, cohesion=type==0 ? 1e5 : 1e4;
        const double trial[3]={-1e6,8e5,9e5};
        double returned[2][3];
        for(int perturbed=0;perturbed<2;++perturbed) {
            p.pls0={0}; p.pls1={1e-3};
            set_mc_material(f, 0);
            p.cohesion0=p.cohesion1={cohesion};
            p.friction_angle0={phi}; p.friction_angle1={phi-(perturbed ? 1e-8 : 0)};
            p.tension_max=0;
            f.set_material();
            check_law_return(f,"tension with a constant or nearly constant friction angle",trial,
                             0,0,perturbed && start_angles);
            returned[perturbed][0]=f.m->stress[0][0];
            returned[perturbed][1]=f.m->stress[0][1];
            returned[perturbed][2]=NDIMS==2 ? (*f.yy)[0] : f.m->stress[0][2];
        }
        for(int k=0;k<3;++k)
            check("tension return continuous in the friction angle",
                  std::fabs(returned[0][k]-returned[1][k])<=1e-6*cohesion,1);
    }
#ifdef THREED
    // Tensile cap at zero: biaxial and triaxial tension and tension-shear corners.
    p.pls0={1}; p.pls1={2};
    set_mc_material(f, 0);
    p.tension_max=0;
    f.set_material();
    const double tension[][3]={{0,2e5,3e5},{1e5,2.9e5,3e5},{-1e6,2e5,3e5},
                               {-1e6,-1e6,3e5},{2e5,2.5e5,3e5}};
    for(const auto& trial : tension) check_law_return(f,"tensile corner",trial);
    for(int d=0;d<3;++d) check("triaxial tension returns to the cap apex",f.m->stress[0][d],0);
    // The default cap c/tan(phi) passes through the cone apex.
    set_mc_material(f, 0);
    const double hydrostatic[3]={3e5,3.2e5,3.5e5};
    check_law_return(f,"cone apex",hydrostatic);
    for(int d=0;d<3;++d) check("cone apex stress",f.m->stress[0][d],1e5*std::sqrt(3.));
#endif
}

// Rate-and-state returns evaluate the same piecewise cohesion law, with rate
// and state held at this step's values.
static void test_rsf_law_returns() {
    std::printf("[Rate-and-state Mohr-Coulomb returns over the strength law]\n");
    MaterialFixture f(MatProps::rh_ep_rsf, 0);
    auto& p=f.m->param.mat;
    const double edge[3]={-1e6,-1e6,-1e5};
    // With a = b = 0 and state model 0 the friction is the static 30 deg, so
    // cohesion 1e5 -> 9e4 over 1e-8 must reach the 90 kPa residual as in EP.
    p.pls0={0}; p.pls1={1e-8};
    set_mc_material(f, 0);
    p.cohesion1={9e4};
    p.direct_a={0}; p.evolution_b={0};
    p.characteristic_velocity={1e-6}; p.characteristic_distance={0.01};
    p.state_var_model=0;
    f.set_material();
    check_law_return(f,"rate-and-state softening past the segment",edge,1e-8);
    // Aging state law with a != b: a plastic update advances the state once,
    // exactly as an elastic update from the same state does.
    p.direct_a={0.01}; p.evolution_b={0.015}; p.state_var_model=1;
    f.set_material();
    const double elastic[3]={-1e6,-9e5,-8e5};
    double state[2];
    for(int plastic=0;plastic<2;++plastic) {
        f.set_principal(plastic ? edge : elastic);
        f.state->assign(f.m->var.nelem,10.);
        f.update();
        check(plastic ? "rate-and-state plastic update" : "rate-and-state elastic update",
              (*f.dpls)[0]>0,plastic);
        state[plastic]=(*f.state)[0];
    }
    check("rate-and-state state advanced once per step",state[1],state[0]);
    // Friction 30 -> 20 deg (within the step and past pls1): the returned
    // stress and the stored friction coefficient follow the final history
    // (option 1) or the start of the step (option 0). With a = b = 0 the
    // coefficient is tan(phi(pls)); with the aging law the stress must lie on
    // the face that the stored coefficient defines.
    const bool start_angles=return_mapping_option==0;
    const double face[3]={-1e6,-5e5,-1e5};
    for(double end : {1e-5,1e-8}) for(int aging=0;aging<2;++aging) {
        p.pls0={0}; p.pls1={end};
        set_mc_material(f, 0);
        p.friction_angle1={20};
        p.direct_a={aging ? 0.01 : 0.}; p.evolution_b={aging ? 0.015 : 0.};
        p.state_var_model=aging;
        f.set_material();
        if(!aging) check_law_return(f,"rate-and-state friction softening",face,0,0,start_angles);
        // One update: the next one would recompute the coefficient anyway.
        f.set_principal(face);
        f.friction->assign(f.m->var.nelem,0.6);
        f.state->assign(f.m->var.nelem,10.);
        f.update();
        const double history=(*f.pls)[0], mu=(*f.friction)[0];
        const auto props=f.m->var.mat->strength_here(0,start_angles ? 0 : history);
        const double amc=props.strength.amc,anphi=props.strength.anphi;
        const double cohesion=amc/(2*std::sqrt(anphi));
        const double static_mu=std::tan(std::asin((anphi-1)/(anphi+1)));
        check("rate-and-state friction softening yields",history>0,1);
        if(!aging) check(start_angles ? "stored friction coefficient of the start of the step"
                                      : "stored friction coefficient of the final history",
                         mu,static_mu);
        else check("stored friction coefficient differs from the static one",
                   std::fabs(mu-static_mu)>1e-3,1);
        const double sine=std::sin(std::atan(mu)), nphi=(1+sine)/(1-sine);
        auto& stress=f.m->stress;
        const double high=NDIMS==2 ? (*f.yy)[0] : stress[0][2];
        check("stress on the face of the stored friction coefficient",
              (stress[0][0]-nphi*high+2*cohesion*std::sqrt(nphi))/(2*cohesion),0);
    }
}

// The switch of rh_evp and rh_evp_rsf (update_stress). In every row the Maxwell candidate
// has the smaller second invariant. The stored stress and plastic strain must be those of
// the Maxwell model where that candidate is on or inside the yield surface, and those of
// the plastic model where it is not.
static void test_evp_candidates() {
    std::printf("[Elasto-visco-plastic candidates and the yield surface]\n");
    const double cut_off=1e4;   // under the apex, 1.7e5 Pa
    struct Case { const char* name; double trial[3]; bool keeps_maxwell; double dilation;
                  double de[2]; };   // de: the in-plane normal strain increments, xx and zz
    // Rows 1 to 6: the Maxwell candidate keeps the mean stress of the trial and relaxes its
    // deviator to 1/3 (dt * shear modulus / viscosity = 1). Each name ends with the part of
    // stress_admissible() that decides the row in 3D; in 2D its last statement decides every
    // row. A "full solve" row is 1e3 Pa from the cut-off in 3D and plane strain; in pure 2D
    // row 4 is on it, the only test of "on" in "on or inside".
    // Row 7, a negative control: only volume_old says that the element dilated, by 1e-6. The
    // Maxwell candidate takes its volume change from trace(de), here zero, as the plastic one
    // does, so its mean stays that of the trial, 2e4 Pa inside the shear line, and the guard
    // keeps it. Were it to take V/V_old - 1, its mean would move by 2.2e4 Pa, outside.
    // Row 8, pure 2D only: from a stress on the shear line (10 Pa inside), shear loading
    // (3.5e-6) with compaction (trace(de) = -6e-6). Both candidates take the same deviatoric
    // increment, but elastic() moves the in-plane mean by (K + G/3) trace(de), -1.5e5 Pa, and
    // maxwell() by K trace(de), -1.3e5 Pa. The trial ends 2e4 Pa inside the shear line and does
    // not yield; the Maxwell candidate, 22 Pa smaller in radius, ends 2e4 Pa outside it.
    const Case cases[]={
        {"far above the cut-off (eigenvalue pre-filter)",       {1e4,3e4,2e4},       false, 0, {}},
        {"just above the cut-off (full solve)",                 {2e3,1.7e4,5e3},     false, 0, {}},
        {"well inside the surface (invariant bounds)",          {-3e4,-1e4,-2e4},    true,  0, {}},
        {"just under the cut-off (full solve)",                 {0,1.5e4,3e3},       true,  0, {}},
        {"only the third normal stress above the cut-off (full solve)",
            {2e3,5e3,1.7e4}, false, 0, {}},
        {"inside, its invariant bounds not (eigenvalue pre-filter)",
            {-1.4e5,4e4,4e4}, true, 0, {}},
        {"volume change only in volume_old, still inside the shear line (eigenvalue pre-filter)",
            {-3.264e5,0,-1.6e5}, true, 1e-6, {}},
        {"shear loading with compaction from the shear line, the Maxwell candidate outside",
            {-3.866e5,-1.34e4,0}, false, 0, {-6.5e-6,0.5e-6}}};
    // Pure 2D has no third normal stress: it runs on the in-plane pair, without the fifth row.
    // Row 8 exists only there: in 3D and plane strain both laws move the mean by K trace(de).
    for(bool pure_2d : {false,true}) for(bool rsf : {false,true})
    for(int n=0;n<8;++n) {
        if(pure_2d && (NDIMS==3 || n==4)) continue;
        if(!pure_2d && n==7) continue;
        const Case& c=cases[n];
        const int models[2]={rsf ? MatProps::rh_evp_rsf : MatProps::rh_evp,
                             c.keeps_maxwell ? MatProps::rh_maxwell
                                             : rsf ? MatProps::rh_ep_rsf : MatProps::rh_ep};
        const int nstored=NSTR+(NDIMS==2 && !pure_2d);   // with the out-of-plane stress
        double stress[2][NSTR+1], history[2];
        for(int k=0;k<2;++k) {
            MaterialFixture f(models[k], 0);
            auto& p=f.m->param.mat;
            set_mc_material(f, 0);
            if(pure_2d) p.is_plane_strain=false;
            const bool loaded=c.de[0]!=0 || c.de[1]!=0;
            if(c.dilation==0 && !loaded) p.tension_max=cut_off;
            else p.visc_min=p.visc_max=1e13;   // the Maxwell candidate keeps its deviator
            p.direct_a={0}; p.evolution_b={0};
            p.characteristic_velocity={1e-6}; p.characteristic_distance={0.01};
            p.state_var_model=0;
            f.set_material();
            f.set_principal(c.trial);
            if(loaded) {
                // The strain rate that gives de over dt, its anti-locked trace the same.
                const double dt=f.m->var.dt;
                for(int e=0;e<f.m->var.nelem;++e) {
                    for(int d=0;d<NDIMS;++d) f.m->strain_rate[e][d]=c.de[d]/dt;
                    (*f.div)[e]=(c.de[0]+c.de[1])/dt;
                }
            }
            if(c.dilation==0) f.update();
            else {
                // On the heap: a device kernel cannot read a vector on the host stack.
                auto* volume_old=new double_vec(f.m->volume);
                for(double& v : *volume_old) v/=1+c.dilation;
                f.m->var.volume_old=volume_old;
                f.update(false);   // a model step, not the trial geometry of the PT solver
                delete volume_old;
            }
            for(int i=0;i<NSTR;++i) stress[k][i]=f.m->stress[0][i];
            stress[k][NSTR]=(*f.yy)[0];
            history[k]=(*f.pls)[0];
        }
        char prefix[160], name[200];
        std::snprintf(prefix,sizeof prefix,"%s%s%s",pure_2d ? "pure 2D, " : "",
                      rsf ? "rate-and-state, " : "",c.name);
        for(int i=0;i<nstored;++i) {
            std::snprintf(name,sizeof name,"%s: stored stress %d",prefix,i);
            check(name,stress[0][i],stress[1][i]);
        }
        std::snprintf(name,sizeof name,"%s: plastic strain",prefix);
        check(name,history[0],history[1]);
        // A row above the cut-off tests nothing where the plastic model does not cut the stress.
        // Row 8 needs the trial inside the surface: the plastic model does not yield.
        if(c.de[0]!=0 || c.de[1]!=0) {
            std::snprintf(name,sizeof name,"%s: the trial is inside",prefix);
            check(name,history[1],0.);
        }
        if(!c.keeps_maxwell && c.dilation==0 && c.de[0]==0 && c.de[1]==0) {
            std::snprintf(name,sizeof name,"%s: the plastic model yields",prefix);
            check(name,history[1]>0,1);
        }
    }
}

// The switch of rh_evp and rh_evp_rsf under Duvaut-Lions (keeps_maxwell() in rheology.cxx).
// The plastic candidate is then the relaxed stress, outside the yield surface by design, and
// the Maxwell candidate wins where it is no farther outside. The trial of rows 1 to 3 is a
// plane shear at a mean stress of -1e5 Pa, 4.5 times the yield deviator; the Maxwell candidate
// relaxes its deviator to 1/3 (dt * shear modulus / viscosity = 1), which leaves it outside
// the shear line by 8.7e4 Pa in principal-stress space. With tau = dt (w = 1/2) the relaxed
// stress is 3.0e5 Pa outside, so the Maxwell stress is kept, which the yield-surface test
// alone would refuse. With tau = 0 the return lies on the surface with the smaller second
// invariant and is kept. With tau = 1e6 dt the relaxed stress is nearly the trial. Row 4 is
// row 7 of test_evp_candidates(), a negative control: only volume_old says that the element
// dilated. Both candidates take their volume change from trace(de), here zero, so the
// Maxwell candidate stays inside the surface with the trial and is kept.
static void test_evp_candidates_duvaut_lions() {
    std::printf("[Elasto-visco-plastic candidates under Duvaut-Lions]\n");
    struct Case { const char* name; double trial[3]; double tau_per_dt; bool keeps_maxwell;
                  double dilation; };
    const Case cases[]={
        {"Maxwell outside, nearer than the relaxed stress", {-7.15e5,5.15e5,-1e5}, 1,   true,  0},
        {"the same trial without relaxation (tau = 0)",     {-7.15e5,5.15e5,-1e5}, 0,   false, 0},
        {"the same trial, long relaxation time",            {-7.15e5,5.15e5,-1e5}, 1e6, true,  0},
        {"volume change only in volume_old, Maxwell inside with the trial",
                                                            {-3.264e5,0,-1.6e5},   1,   true,  1e-6}};
    for(bool pure_2d : {false,true}) for(bool rsf : {false,true})
    for(const Case& c : cases) {
        if(pure_2d && NDIMS==3) continue;
        const int models[2]={rsf ? MatProps::rh_evp_rsf : MatProps::rh_evp,
                             c.keeps_maxwell ? MatProps::rh_maxwell
                                             : rsf ? MatProps::rh_ep_rsf : MatProps::rh_ep};
        const int nstored=NSTR+(NDIMS==2 && !pure_2d);   // with the out-of-plane stress
        double stress[2][NSTR+1], history[2];
        for(int k=0;k<2;++k) {
            MaterialFixture f(models[k], 0);
            auto& p=f.m->param.mat;
            set_mc_material(f, 0);
            if(pure_2d) p.is_plane_strain=false;
            if(c.dilation!=0) p.visc_min=p.visc_max=1e13;   // the Maxwell candidate keeps its deviator
            p.direct_a={0}; p.evolution_b={0};
            p.characteristic_velocity={1e-6}; p.characteristic_distance={0.01};
            p.state_var_model=0;
            p.duvaut_lions=true;
            p.duvaut_lions_time={c.tau_per_dt*f.m->var.dt};
            f.set_material();
            f.set_principal(c.trial);
            if(c.dilation==0) f.update();
            else {
                // On the heap: a device kernel cannot read a vector on the host stack.
                auto* volume_old=new double_vec(f.m->volume);
                for(double& v : *volume_old) v/=1+c.dilation;
                f.m->var.volume_old=volume_old;
                f.update(false);   // the path that reads the element's own volume change
                delete volume_old;
            }
            for(int i=0;i<NSTR;++i) stress[k][i]=f.m->stress[0][i];
            stress[k][NSTR]=(*f.yy)[0];
            history[k]=(*f.pls)[0];
        }
        char prefix[160], name[200];
        std::snprintf(prefix,sizeof prefix,"%s%s%s",pure_2d ? "pure 2D, " : "",
                      rsf ? "rate-and-state, " : "",c.name);
        for(int i=0;i<nstored;++i) {
            std::snprintf(name,sizeof name,"%s: stored stress %d",prefix,i);
            check(name,stress[0][i],stress[1][i]);
        }
        std::snprintf(name,sizeof name,"%s: plastic strain",prefix);
        check(name,history[0],history[1]);
        // Rows the plastic model wins test nothing if it does not yield.
        if(!c.keeps_maxwell && c.dilation==0) {
            std::snprintf(name,sizeof name,"%s: the plastic model yields",prefix);
            check(name,history[1]>0,1);
        }
    }
}

// Laws that jump up where the return would land, so that no increment records
// itself: the run stops with status 54 and that cause.
// tau_per_dt: with rh_evp, the Duvaut-Lions relaxation time in time steps (0: off). A
// rejected return leaves no relaxed stress to compare the Maxwell stress with, so the run must
// stop at every tau.
static void test_rejected_jump(bool cap, int model=MatProps::rh_ep, double tau_per_dt=0) {
    // Option 1 for the cap: the fixture reads it when it is built.
    return_mapping_option=cap ? 1 : 0;
    MaterialFixture f(model, 0);
    set_mc_material(f, 0);
    auto& p=f.m->param.mat;
    if(cap) {
        // No cohesion and friction 30 -> 0 deg over 1.5e-6, with the end-of-step
        // angles: the tensile cap opens from 0 to 1e5 Pa where the friction reaches 0.
        // Hydrostatic tension 2e5 Pa returns past that on the closed cap and short of
        // it on the open one. In 2D, pure 2D: plane strain measures plastic strain by
        // its largest shear, which this flow leaves at 0.
        p.is_plane_strain=false;
        p.pls0={0}; p.pls1={1.5e-6};
        p.cohesion0=p.cohesion1={0};
        p.friction_angle0={30}; p.friction_angle1={0};
        p.tension_max=1e5;
        f.set_material();
        const double trial[3]={2e5,2e5,2e5};
        f.set_principal(trial);
    }
    else {
        // Cohesion rises 1e4 -> 1e5 at 1e-5: the weaker strength returns past the rise
        // (1.26e-5) and the stronger short of it (7.4e-6).
        p.pls0=p.pls1={1e-5};
        p.cohesion0={1e4}; p.cohesion1={1e5};
        // A viscosity, read by rh_evp only, that leaves the Maxwell candidate outside the
        // surface too, with the smaller second invariant. No candidate can be stored.
        p.visc_min=p.visc_max=1e13;
        if(tau_per_dt>0) {
            p.duvaut_lions=true;
            p.duvaut_lions_time={tau_per_dt*f.m->var.dt};
        }
        f.set_material();
        const double trial[3]={-1.2e6,-2e5,-1e5};
        f.set_principal(trial);
    }
    f.update();
}

// A non-finite trial has no admissible return. update_stress must stop the
// process with status 54; check.sh runs this case separately, in 2D both in
// plane strain and in pure 2D.
static void test_rejected_mc_return(bool pure_2d) {
    MaterialFixture f(MatProps::rh_ep, 0);
    if (pure_2d) f.m->param.mat.is_plane_strain=false;
    set_mc_material(f, 0);
    const double trial[3]={std::nan(""),-1e6,-1e5};
    f.set_principal(trial);
    f.update();
}

#ifdef THREED
// Two equal principal stresses split only by shears near underflow, the rounding a
// confined column leaves, send dsyevh3 to its QL fallback with a first row far below
// the diagonal. The return must match the same state without them.
static void test_tiny_shear_return() {
    std::printf("[Mohr-Coulomb return with near-underflow shear]\n");
    MaterialFixture f(MatProps::rh_ep, 0);
    set_mc_material(f, 0);
    const double trial[3]={-1e6,-1e6,-1e5};
    f.set_principal(trial);
    f.update();
    double reference[NSTR];
    for(int d=0;d<NSTR;++d) reference[d]=f.m->stress[0][d];
    f.set_principal(trial);
    for(int e=0;e<f.m->var.nelem;++e) {
        f.m->stress[e][4]=-4.9e-88;
        f.m->stress[e][5]=-6e-16;
    }
    f.update();
    for(int d=0;d<NSTR;++d)
        check("near-underflow shear leaves the return unchanged",f.m->stress[0][d],reference[d]);
}

// R diag(p) R^T, in the order {XX, YY, ZZ, XY, XZ, YZ}.
static void rotate_principal(const double R[3][3], const double p[3], double s[NSTR]) {
    const int pairs[NSTR][2]={{0,0},{1,1},{2,2},{0,1},{0,2},{1,2}};
    for(int d=0;d<NSTR;++d) {
        s[d]=0;
        for(int k=0;k<3;++k) s[d]+=R[pairs[d][0]][k]*p[k]*R[pairs[d][1]][k];
    }
}

// A deviator 1e-2 of a -1e8 Pa mean, no friction: the return lands on the Tresca face,
// so a rotated trial checks both the eigenvalues and the vectors of the solve. The
// tolerance, 1e-8 of the deviator, lies between the error of a solve of the full
// tensor (above 1e-2 here) and that of the deviator (below 1e-12).
static void test_rotated_isotropic_return() {
    std::printf("[Mohr-Coulomb return of a rotated, nearly isotropic trial]\n");
    MaterialFixture f(MatProps::rh_ep, 0);
    set_mc_material(f, 0);
    auto& p=f.m->param.mat;
    p.friction_angle0=p.friction_angle1={0};
    p.cohesion0=p.cohesion1={4e5};
    f.set_material();
    const double deviator=1e6, trial[3]={-1e8,-1e8+0.2*deviator,-1e8+deviator};
    f.set_principal(trial);
    f.update();
    const double returned[3]={f.m->stress[0][0],f.m->stress[0][1],f.m->stress[0][2]};
    // Face 2c = 8e5 Pa wide, to rounding of the 1e8 Pa mean.
    check("the trial returns to the Tresca face",std::fabs(returned[2]-returned[0]-8e5)<1e-6,1);
    for(int r=1;r<=16;++r) {
        // Fixed rotations, from normalised quaternions.
        double q[4]={std::cos(1.3*r),std::sin(0.7*r),std::cos(2.1*r),std::sin(1.1*r)};
        const double n=std::sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]+q[3]*q[3]);
        for(double& x : q) x/=n;
        const double a=q[0],b=q[1],c=q[2],d=q[3];
        const double R[3][3]={{a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)},
                              {2*(b*c+a*d),a*a-b*b+c*c-d*d,2*(c*d-a*b)},
                              {2*(b*d-a*c),2*(c*d+a*b),a*a-b*b-c*c+d*d}};
        double rotated[NSTR],expected[NSTR];
        rotate_principal(R,trial,rotated);
        rotate_principal(R,returned,expected);
        for(int e=0;e<f.m->var.nelem;++e) {
            for(int k=0;k<NSTR;++k) f.m->stress[e][k]=rotated[k];
            (*f.pls)[e]=(*f.dpls)[e]=0;
        }
        f.update();
        double error=0;
        for(int k=0;k<NSTR;++k)
            error=std::max(error,std::fabs(f.m->stress[0][k]-expected[k])/deviator);
        if(error>=1e-8) std::printf("  rotation %d: error %.3g of the deviator\n",r,error);
        check("rotated return is the rotated principal return",error<1e-8,1);
    }
}
#endif

// dsyevh3 on one symmetric matrix scaled from 1e-300 to 1e30: the eigenvalues scale
// with it and Q diag(w) Q^T rebuilds it. Below ~1e-7 the eigenvalues come from the QL
// fallback, whose first Householder reflection is built from the small first row.
static void test_eigen_scales() {
    std::printf("[3x3 eigensystem across input scales]\n");
    const double B[3][3]={{1,0.5,2},{0.5,3,-0.7},{2,-0.7,2}};
    auto solve=[&](double scale,double w[3],double& rebuilt) {
        double A[3][3],Q[3][3];
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) A[i][j]=scale*B[i][j];
        // A NaN would drop out of std::max and break the sort below: check
        // finiteness first and stop there.
        bool solved=dsyevh3(A,Q,w)==0;
        for(int i=0;i<3;++i) {
            solved=solved && std::isfinite(w[i]);
            for(int j=0;j<3;++j) solved=solved && std::isfinite(Q[i][j]);
        }
        rebuilt=0;
        if(!solved) return false;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            double a=0;
            for(int m=0;m<3;++m) a+=Q[i][m]*w[m]*Q[j][m];
            rebuilt=std::max(rebuilt,std::fabs(a-A[i][j])/(3*scale));
        }
        std::sort(w,w+3);
        return true;
    };
    double unit[3],rebuilt;
    check("unit-scale eigensystem is finite",solve(1,unit,rebuilt),1);
    for(int p=-300;p<=30;p+=10) {
        const double scale=std::pow(10.0,p);
        double w[3];
        const bool solved=solve(scale,w,rebuilt);
        double eigen=0;
        for(int i=0;i<3;++i) eigen=std::max(eigen,std::fabs(w[i]/scale-unit[i])/3);
        const bool ok=solved && eigen<1e-12 && rebuilt<1e-12;
        if(!ok) std::printf("  scale 1e%d: %s, eigenvalue error %.3g, rebuilt error %.3g\n",
                            p,solved?"finite":"failed or not finite",eigen,rebuilt);
        check("eigensystem scales with the matrix",ok,1);
    }
}

static void test_pt_norm() {
    std::printf("[PT projected residual reduction]\n");
    auto* m = new Fixture();
    build_mesh(*m);
    auto* constraints = new VelocityConstraints(m->var.nnode);
    for(int n=0;n<m->var.nnode;++n) constraints->free_rank[n]=NDIMS;
    for (int first : {0, m->var.nnode-2})
    for(double scale : {1.,1e200,1e-200}) {
        for(int n=0;n<m->var.nnode;++n)
            for(int d=0;d<NDIMS;++d) m->force[n][d]=0;
        m->force[first][0]=3*scale;
        m->force[first+1][NDIMS-1]=-4*scale;
        const double expected=scale*std::sqrt(25./(m->var.nnode*NDIMS));
        check("scaled residual ratio",pt_residual_rms(m->var,*constraints,m->force)/expected,1);
    }
    for(int n=0;n<m->var.nnode;++n) constraints->free_rank[n]=0;
    check("no free residual",pt_residual_rms(m->var,*constraints,m->force),0);
    m->force[0][0]=std::numeric_limits<double>::quiet_NaN();
    check("nonfinite force rejected",std::isnan(pt_residual_rms(m->var,*constraints,m->force)),1);
    m->force[0][0]=0;
    m->vel[0][0]=std::numeric_limits<double>::infinity();
    check("nonfinite velocity rejected",std::isnan(pt_residual_rms(m->var,*constraints,m->force)),1);
    delete constraints; delete m;
}

#ifndef THREED
static void test_mixed_stress_trace()
{
    Fixture &m = *new Fixture();
    build_mesh(m);
    bind_fields(m, 273);
    m.param.control.has_hydraulic_diffusion = true;
    m.param.mat.nmat = 2;
    m.param.mat.is_plane_strain = true;
    m.param.mat.visc_exponent = {1, 1};
    m.param.mat.visc_coefficient = {1, 1};
    m.param.mat.fluid_bulk_modulus = 2e9;
    m.param.ic.porosity = {0, 0.3};
    m.markers = {{1, 0}, {0, 1}};
    reset_material(m);

    // Every plane-strain trace has three normal stresses, porous or not.
    double_vec &trace_increment = *new double_vec{12, 12}, &stressyy = *new double_vec(2, 0);
    double_vec &volume_n = *new double_vec(m.var.nnode, m.volume[0]);
    double_vec element_work(2), nodal_work(m.var.nnode);
    volume_n[0] += m.volume[1];
    m.var.dpressure = &trace_increment;
    m.var.volume_n = &volume_n;
    NMD_stress(m.var, m.stress, nodal_work, element_work, &stressyy);
    #pragma acc wait
    for (int e = 0; e < m.var.nelem; ++e)
        for (int d = 0; d < NDIMS; ++d)
            check("equal mean stress across porous and nonporous elements", m.stress[e][d], 0);

    trace_increment = {0, 18};
    NMD_stress(m.var, m.stress, nodal_work, element_work, &stressyy);
    #pragma acc wait
    check("in-plane correction in nonporous element", m.stress[0][0], 1);
    check("out-of-plane correction in nonporous element", stressyy[0], 1);
    check("in-plane correction in porous element", m.stress[1][0], -1);
    check("out-of-plane correction in porous element", stressyy[1], -1);
    delete &trace_increment; delete &stressyy; delete &volume_n;
    delete m.var.mat; delete &m;
}
#endif

static void bind_darcy_material(Fixture *m) {
    auto& p=m->param.mat;
    p.nmat=1; p.rheol_type=MatProps::rh_elastic;
    p.rho0={2500}; p.alpha={0}; m->param.ic.porosity={0.2};
    p.bulk_modulus={1e9}; p.shear_modulus={1e9};
    p.visc_exponent={1}; p.visc_coefficient={1};
    p.biot_coeff={1}; p.heat_capacity={1}; p.therm_cond={1};
    p.fluid_bulk_modulus=2e9; p.hydraulic_perm={1e-12}; p.grain_compressibility={1.0/37e9};
    p.fluid_visc=1e-3; p.fluid_rho0=1200; p.fluid_alpha=0;
    reset_material(*m);
}

static void test_darcy_gravity_limit() {
    std::printf("[Darcy zero-gravity and hydrostatic invariants]\n");
    auto* m = new Fixture();
    build_mesh(*m);
    m->param.control.has_PT = true; // this fixture prescribes total-stress increments
    const int nn=m->var.nnode, ne=m->var.nelem;
    bind_fields(*m,273.0);
    auto* mass=new double_vec(nn,1.0);
    auto* rate=new double_vec(nn,0.0);
    auto* old_mean=new double_vec(ne,0.0);
    auto* flags=new uint_vec(nn,0);
    m->var.nodal_pressure_storage=mass; m->var.bcflag=flags; m->var.dt=1;
    bind_darcy_material(m);
    auto& p=m->param.mat;
    double_vec reference(nn,0.0);
    for(int driven=0;driven<2;++driven) for(double gravity : {0.0,10.0}) {
        m->param.control.gravity=gravity;
        for(int n=0;n<nn;++n) {
            m->pressure[n]=2e5+driven*1e5*m->coord[n][0]-1200*gravity*m->coord[n][NDIMS-1];
            m->pressure_increment[n]=0;
        }
        update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                             *rate,m->tmp_result,m->stress,*old_mean);
        #pragma acc wait
        double net=0,work=0;
        for(int n=0;n<nn;++n) {
            check("finite Darcy pressure",std::isfinite(m->pressure[n]),1);
            check("finite Darcy increment",std::isfinite(m->pressure_increment[n]),1);
            net+=(*mass)[n]*m->pressure_increment[n];
            work+=driven*1e5*m->coord[n][0]*m->pressure_increment[n];
            if(!driven) check("constant potential stationary",m->pressure_increment[n],0);
            if(gravity==0) reference[n]=m->pressure_increment[n];
            else check("hydrostatic background leaves flux unchanged",m->pressure_increment[n],reference[n]);
        }
        check("closed-system fluid conservation",net,0);
        if(driven) check("nonconstant pressure diffuses",work>0,1);
    }
    // Prescribe an undrained elastic compression, independently enforcing
    // zeta = alpha*eps_v + p/M = 0 and sigma = C:eps - alpha*p*I.
    // The production pressure update must recover this pressure from stress.
    m->param.control.gravity=0;
    m->param.control.has_hydraulic_diffusion=true;
    for (double alpha : {0.2,0.6,1.0}) for (double grain_bulk : {2.5e9,1e30}) {
        p.biot_coeff[0]=alpha; p.grain_compressibility[0]=1.0/grain_bulk;
        reset_material(*m);
        const double inv_M=0.2/2e9+(alpha-0.2)/grain_bulk;
        const double eps_v=-1e-5;
        const double pressure=-alpha*eps_v/inv_M;
        const double mean_modulus=1e9+(NDIMS==2 ? 1e9/3 : 0);
        const double mean_stress=mean_modulus*eps_v-alpha*pressure;
        std::fill(mass->begin(),mass->end(),0);
        for(int e=0;e<ne;++e) {
            for(int i=0;i<NODES_PER_ELEM;++i)
                (*mass)[m->connectivity[e][i]]+=hydraulic_storage(m->param,*m->var.mat,e)*m->volume[e]/NODES_PER_ELEM;
            for(int s=0;s<NSTR;++s) m->stress[e][s]=(s<NDIMS ? mean_stress : 0);
        }
        for(double dt : {0.1,1.0}) {
            m->var.dt=dt;
            std::fill(m->pressure.begin(),m->pressure.end(),0);
            update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                                 *rate,m->tmp_result,m->stress,*old_mean);
            for(int n=0;n<nn;++n) {
                check("undrained pressure from accepted stress",m->pressure[n]/pressure,1);
                check("undrained fluid content",(alpha*eps_v+inv_M*m->pressure[n])/std::abs(alpha*eps_v),0);
                check("pending increment is negative pressure change",m->pressure_increment[n]/pressure,-1);
            }
        }
        check("diffusivity uses current pressure storage",
              hydraulic_diffusivity(m->param,*m->var.mat,0),
              1e-12/1e-3/(inv_M+alpha*alpha/mean_modulus));
        m->param.control.gravity=10;
        m->param.ic.undrained_uniaxial_load=1e5;
        initial_hydrostatic_state(m->param,m->var,m->pressure,m->pressure_increment);
        const double H=1e9+4e9/3;
        const double initial_pressure=alpha*1e5/(H*inv_M+alpha*alpha);
        for(int n=0;n<nn;++n)
            check("uniaxial undrained initial loading",(m->pressure[n]+1200*10*m->coord[n][NDIMS-1])/initial_pressure,1);
        m->param.control.gravity=0;
    }
    {
        const bool thermal_pressurization = m->param.control.has_thermal_pressurization;
        m->param.control.has_thermal_pressurization = true;
        p.alpha={3e-5}; p.fluid_alpha=2e-4; p.biot_coeff={0.6};
        reset_material(*m);
        auto& old_temperature=m->old_temperature;
        old_temperature.assign(nn,273);
        m->var.old_temperature=&old_temperature;
        m->temperature.assign(nn,283); m->pressure.assign(nn,0);
        std::fill(mass->begin(),mass->end(),0.0);
        std::fill(m->stress.data(),m->stress.data()+ne*NSTR,0.0);
        const double storage=hydraulic_storage(m->param,*m->var.mat,0);
        for(int e=0;e<ne;++e) for(int j=0;j<NODES_PER_ELEM;++j)
            (*mass)[m->connectivity[e][j]]+=storage*m->volume[e]/NODES_PER_ELEM;
        m->var.dt=0.1; m->param.control.gravity=0;
        update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                             *rate,m->tmp_result,m->stress,*old_mean);
        const double beta=0.2*2e-4+(0.6-0.2)*3e-5;
        const double thermal=beta-0.6e9*3e-5*hydraulic_mean_stress_compliance(*m->var.mat,0);
        for(int n=0;n<nn;++n)
            check("sealed fixed-stress thermal pressure",m->pressure[n],thermal*10/storage);
        const bool inertia = m->param.control.is_quasi_static;
        const bool feedback = m->param.control.has_poroelastic_pressure_feedback;
        m->param.control.has_PT = false;
        m->param.control.is_quasi_static = false;
        m->param.control.has_poroelastic_pressure_feedback = false;
        m->pressure.assign(nn,0);
        update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                             *rate,m->tmp_result,m->stress,*old_mean);
        for (int n = 0; n < nn; ++n)
            check("thermal source follows reduced storage with physical inertia",m->pressure[n],thermal*10/storage);
        m->param.control.has_PT = true;
        m->param.control.is_quasi_static = inertia;
        m->param.control.has_poroelastic_pressure_feedback = feedback;
        auto& balance=m->balance; balance.assign(5,0); m->var.fluid_balance=&balance;
        m->pressure.assign(nn,0);
        std::fill(flags->begin(),flags->end(),BOUNDZ1); m->param.bc.hbc_type[iboundz1]=hbc_hold_initial_pressure;
        update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                             *rate,m->tmp_result,m->stress,*old_mean);
        double volume=0;
        for(int e=0;e<ne;++e) volume+=m->volume[e];
        check("drained thermal pressure remains prescribed",m->pressure[0],0);
        check("drained thermal outflow",balance[3],-thermal*10*volume);
        m->var.fluid_balance=nullptr;
        std::fill(flags->begin(),flags->end(),0); m->param.bc.hbc_type[iboundz1]=hbc_no_flow;
        m->param.control.has_thermal_pressurization = thermal_pressurization;
        m->var.old_temperature=nullptr;
        p.alpha={0}; p.fluid_alpha=0;
    }
    reset_material(*m);
    {
        p.hydraulic_perm={0}; p.dual_porosity_storage={1}; p.dual_porosity_exchange={0.1};
        reset_material(*m);
        auto& matrix=m->matrix_pressure; matrix.assign(ne,0); m->var.matrix_pressure=&matrix;
        std::fill(mass->begin(),mass->end(),0.0);
        for(int e=0;e<ne;++e) for(int j=0;j<NODES_PER_ELEM;++j)
            (*mass)[m->connectivity[e][j]]+=0.5*m->volume[e]/NODES_PER_ELEM;
        double previous=0;
        for(double dt : {0.02,0.01}) {
            std::fill(matrix.begin(),matrix.end(),0);
            m->pressure.assign(nn,1); m->var.dt=dt;
            for(int k=0;k<int(10/dt);++k)
                update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                                     *rate,m->tmp_result,m->stress,*old_mean);
            const double exact=1.0/3+2.0/3*std::exp(-3.0);
            const double error=std::abs(m->pressure[0]-exact);
            check("exchange first-order time convergence",previous==0 || error<0.51*previous,1);
            previous=error;
            for(int n=0;n<nn;++n) check("exchange homogeneous transport pressure",m->pressure[n],m->pressure[0]);
            for(int e=0;e<ne;++e) check("exchange conserves total reservoir fluid",0.5*m->pressure[0]+matrix[e],0.5);
        }
        m->pressure.assign(nn,1); std::fill(matrix.begin(),matrix.end(),0); m->var.dt=50;
        update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                             *rate,m->tmp_result,m->stress,*old_mean);
        check("large fixed step uses stable explicit exchange substeps",m->pressure[0]>0 && m->pressure[0]<1,1);
        for(int n=0;n<nn;++n)
            check("pending pressure increment spans every substep",m->pressure_increment[n],1-m->pressure[n]);
        for(int e=0;e<ne;++e) check("subcycled exchange fluid balance",0.5*m->pressure[0]+matrix[e],0.5);
        for (double &value : *mass) value *= 2;
        m->var.hydro_step_limit = 0;
        m->pressure.assign(nn,1);
        std::fill(matrix.begin(),matrix.end(),0);
        m->var.dt = 10;
        previous = 1;
        for (int k = 0; k < 4; ++k) {
            update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                                 *rate,m->tmp_result,m->stress,*old_mean);
            #pragma acc wait
            for (int n = 0; n < nn; ++n) {
                check("equal-capacity exchange stays above equilibrium",m->pressure[n] >= .5-1e-14,1);
                check("equal-capacity exchange decays monotonically",m->pressure[n] <= previous+1e-14,1);
                check("equal-capacity exchange stays spatially uniform",m->pressure[n],m->pressure[0]);
            }
            for (int e = 0; e < ne; ++e) check("equal-capacity exchange conserves fluid",m->pressure[0]+matrix[e],1);
            previous = m->pressure[0];
        }
        check("equal-capacity exchange approaches equilibrium",previous < .50001,1);
        m->var.matrix_pressure=nullptr;
        p.dual_porosity_exchange.clear(); p.dual_porosity_storage.clear(); p.hydraulic_perm={1e-12};
    }
    {
        const bool feedback=m->param.control.has_poroelastic_pressure_feedback;
        m->param.control.has_poroelastic_pressure_feedback=true;
        p.biot_coeff={.6}; p.dual_porosity_storage={1e-9};
        auto& strain=m->strain; strain.resize(ne,0.0);
        auto& matrix=m->matrix_pressure; matrix.assign(ne,2e5);
        m->var.strain=&strain; m->var.matrix_pressure=&matrix;
        m->pressure.assign(nn,1e5); m->pressure_increment.assign(nn,-100);
        for(int e=0;e<ne;++e) strain[e][0]=.001;
        reset_material(*m);
        const double storage=hydraulic_inverse_biot_modulus(*m->var.mat,0,m->var.mat->phi0(0));
        ContentRemap remap(m->param,m->var);
        remap.transfer(m->param,m->var,m->coord,m->connectivity);
        m->pressure.assign(nn,2e5); m->pressure_increment.assign(nn,-500);
        matrix.assign(ne,3e5);
        for(int e=0;e<ne;++e) {
            strain[e][0]=.002;
            for(int d=0;d<NSTR;++d) m->stress[e][d]=0;
        }
        remap.restore(m->param,m->var,*rate,{});
        for(int n=0;n<nn;++n) {
            check("remap physical content independent of strain interpolation",
                  (storage*(m->pressure[n]-1e5)+.6*.001)/(.6*.001),0);
            check("remap numerical buffer independent of physical water",m->pressure_increment[n],-100);
        }
        for(int e=0;e<ne;++e) {
            check("remap preserves immobile reservoir separately",matrix[e],2e5);
            const int n=m->connectivity[e][0];
            check("remap retains mechanical effective-stress reference",
                  (m->stress[e][0]+.6*(m->pressure[n]+m->pressure_increment[n]))/1e5,
                  .6*(2e5-500)/1e5);
        }
        ContentRemap fixed(m->param,m->var);
        fixed.transfer(m->param,m->var,m->coord,m->connectivity);
        const double fixed_pressure=m->pressure[0];
        for(int e=0;e<ne;++e) strain[e][0]+=.0001;
        std::fill(flags->begin(),flags->end(),BOUNDZ1); m->param.bc.hbc_type[iboundz1] = hbc_hold_initial_pressure;
        fixed.restore(m->param,m->var,*rate,{});
        for(int n=0;n<nn;++n)
            check("all-Dirichlet remap preserves held pressure",m->pressure[n],fixed_pressure);

        std::fill(flags->begin(),flags->end(),0);
        (*flags)[0] = BOUNDZ1;
        m->param.bc.hbc_type[iboundz1] = hbc_prescribed_pressure;
        m->param.bc.hbc_val[iboundz1] = 2e5;
        m->pressure.assign(nn,1e5);
        m->pressure_increment.assign(nn,0);
        for (int e = 0; e < ne; ++e)
            m->stress[e][0] = -1e6;
        ContentRemap prescribed(m->param,m->var);
        prescribed.transfer(m->param,m->var,m->coord,m->connectivity);
        prescribed.restore(m->param,m->var,*rate,{});
        check("remap sets the prescribed pressure exactly",m->pressure[0] == 2e5,1);
        double content_change = 0;
        for (int e = 0; e < ne; ++e) {
            double mean_change = 0;
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                mean_change += (m->pressure[m->connectivity[e][j]] - 1e5)/NODES_PER_ELEM;
            content_change += storage*m->volume[e]*mean_change;
            check("prescribed-pressure remap preserves effective stress",
                  (m->stress[e][0] + .6*mean_change)/1e6,-1);
        }
        check("prescribed-pressure remap conserves fluid content",content_change/(storage*1e5),0);

        std::fill(flags->begin(),flags->end(),BOUNDZ1);
        m->param.bc.hbc_val[iboundz1] = 1e-9;
        m->pressure.assign(nn,1e8);
        update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                             *rate,m->tmp_result,m->stress,*old_mean);
        for (int n = 0; n < nn; ++n)
            check("prescribed pressure survives a large drop",m->pressure[n] == 1e-9,1);

        std::fill(flags->begin(),flags->end(),0);
        m->param.bc.hbc_type[iboundz1] = hbc_no_flow;
        m->var.strain=nullptr;
        m->var.matrix_pressure=nullptr;
        p.dual_porosity_storage.clear();
        m->param.control.has_poroelastic_pressure_feedback=feedback;
    }
    p.biot_coeff[0]=0.6; p.grain_compressibility[0]=1.0/2.5e9;
    p.permeability_evolution_option=1;
    m->var.pore_strain=new double_vec(ne,0);
    m->var.etmp=new double_vec(ne);
    m->strain_rate.resize(ne,0.0);
    m->var.strain_rate=&m->strain_rate;
    reset_material(*m);
    double_vec phi(ne,0.2);
    for(int step=0;step<10;++step) {
        m->var.dt=0.1;
        std::fill(m->pressure_increment.begin(),m->pressure_increment.end(),-1000*(step+1));
        for(int e=0;e<ne;++e) {
            m->strain_rate[e][0]=(e+1)*1e-3;
            const double deps=0.1*(e+1)*1e-3+1000*(step+1)/2.5e9;
            // Independent RK4 integration of dphi/deps = alpha - phi.
            for(int j=0;j<100;++j) {
                const double h=deps/100;
                const double a=0.6-phi[e], b=0.6-(phi[e]+h*a/2);
                const double c=0.6-(phi[e]+h*b/2), d=0.6-(phi[e]+h*c);
                phi[e]+=h*(a+2*b+2*c+d)/6;
            }
        }
        update_porosity(m->param,m->var);
        for(int e=0;e<ne;++e) {
            const double actual=m->var.mat->phi(e);
            check("Biot porosity against integrated pore-volume law",actual,phi[e]);
            const double resistance=m->var.mat->perm(e)/1e-12*(1-actual)*(1-actual)/(actual*actual*actual);
            check("Kozeny-Carman pore resistance",resistance,0.8*0.8/(0.2*0.2*0.2));
        }
    }
    p.permeability_evolution_option=2;
    for (double exponent : {0.5, 3.0, 5.0}) {
        p.permeability_exponent={exponent};
        reset_material(*m);
        double previous=1e-12;
        for (double eps : {0.0, 0.05, 0.1, 0.05, 0.0, -0.1}) {
            std::fill(m->var.pore_strain->begin(),m->var.pore_strain->end(),eps);
            const double phi=0.6-0.4*std::exp(-eps);
            const double k=m->var.mat->perm(0);
            if (eps == 0)
                check("power law returns to reference permeability",k/1e-12,1);
            else
                check("power law logarithmic sensitivity",std::log(k/1e-12)/std::log(phi/0.2),exponent);
            if (eps < 0) check("power law compaction reduces permeability",k < previous,1);
            previous=k;
        }
    }
    p.hydraulic_perm={0};
    p.permeability_exponent={1e300};
    reset_material(*m);
    std::fill(m->var.pore_strain->begin(),m->var.pore_strain->end(),0.1);
    check("impermeable power law avoids zero times overflow",m->var.mat->perm(0),0);
    delete m->var.pore_strain; delete m->var.etmp;
    m->var.pore_strain = nullptr;
    m->var.etmp = nullptr;
    p.permeability_evolution_option = 0;
    {
        const double alpha = .6, pore_saturation_alpha = 2e-4;
        const double target = -5000, interpolated = -1000, pending = -125;
        const auto bishop = [pore_saturation_alpha](double pressure) {
            return pressure*std::exp(pore_saturation_alpha*std::min(0.0,pressure));
        };
        m->strain.resize(ne,0.0);
        m->var.strain = &m->strain;
        p.biot_coeff = {alpha};
        p.pore_saturation_option = {saturation_gardner};
        p.pore_saturation_alpha = {pore_saturation_alpha};
        p.pore_saturation_n = {0};
        p.pore_saturation_residual = {.1};
        p.is_plane_strain = NDIMS == 2;
        double_vec &stressyy = *new double_vec(ne,0.0);
        m->var.stressyy = &stressyy;
        m->param.control.is_quasi_static = false;
        (*flags)[0] = BOUNDZ1;
        m->param.bc.hbc_type[iboundz1] = hbc_hold_initial_pressure;
        reset_material(*m);
        for (bool feedback : {false,true}) {
            m->param.control.has_poroelastic_pressure_feedback = feedback;
            for (bool pt : {true,false}) {
                m->param.control.has_PT = pt;
                const double interpolated_pending = feedback && pt ? pending+250 : pending;
                m->pressure.assign(nn,target);
                m->pressure_increment.assign(nn,pending);
                ContentRemap remap(m->param,m->var);
                remap.transfer(m->param,m->var,m->coord,m->connectivity);
                for (int n = 1; n < nn; ++n) {
                    m->pressure[n] = interpolated;
                    m->pressure_increment[n] = interpolated_pending;
                }
                for (int e = 0; e < ne; ++e)
                    for (int d = 0; d < NSTR; ++d) m->stress[e][d] = 0;
                stressyy.assign(ne,0.0);
                remap.restore(m->param,m->var,*rate,{});
                check("unsaturated remap preserves Dirichlet pressure",m->pressure[0],target);
                for (int n = 1; n < nn; ++n) {
                    check("unsaturated remap restores free-node content",m->pressure[n],target);
                    check("unsaturated remap restores pending pressure",m->pressure_increment[n],pending);
                }
                for (int e = 0; e < ne; ++e) {
                    double before = 0, after = 0;
                    for (int j = 0; j < NODES_PER_ELEM; ++j) {
                        const int n = m->connectivity[e][j];
                        const double offset = pt ? (n == 0 ? pending : interpolated_pending) : 0;
                        before += bishop((n == 0 ? target : interpolated)+offset);
                        after += bishop(m->pressure[n]+(pt ? m->pressure_increment[n] : 0));
                    }
                    for (int d = 0; d < NDIMS; ++d)
                        check("unsaturated remap preserves effective stress",
                              m->stress[e][d]+alpha*after/NODES_PER_ELEM,alpha*before/NODES_PER_ELEM);
                    if (p.is_plane_strain)
                        check("unsaturated remap preserves transverse effective stress",
                              stressyy[e]+alpha*after/NODES_PER_ELEM,alpha*before/NODES_PER_ELEM);
                }
            }
        }
        delete &stressyy;
    }
    delete m->var.mat; delete flags; delete old_mean; delete rate; delete mass; delete m;
}

static void test_thermal_subcycling() {
    std::printf("[Explicit heat eigenmode, conservation and capacity changes]\n");
    auto* m = new Fixture();
    build_mesh(*m);
    const int nn = m->var.nnode, ne = m->var.nelem;
    bind_fields(*m, 273);
    auto& source = m->heat_source;
    auto& capacity = m->thermal_mass;
    auto& old_temperature = m->old_temperature;
    auto& flags = m->boundary_flags;
    source.assign(ne, 0); capacity.resize(nn);
    old_temperature.assign(nn, 273); flags.assign(nn, 0);
    m->var.radiogenic_source = &source;
    m->var.tmass = &capacity;
    m->var.bcflag = &flags;
    m->var.old_temperature = &old_temperature;
    auto& p = m->param.mat;
    p.nmat=1; p.rheol_type=MatProps::rh_elastic;
    p.rho0={1}; p.alpha={0}; m->param.ic.porosity={0.2};
    p.bulk_modulus={1e9}; p.shear_modulus={1e9};
    p.visc_exponent={1}; p.visc_coefficient={1};
    p.biot_coeff={1}; p.heat_capacity={1}; p.therm_cond={1};
    p.fluid_bulk_modulus=2e9; p.hydraulic_perm={0}; p.grain_compressibility={0};
    p.fluid_visc=1e-3; p.fluid_rho0=1; p.fluid_heat_capacity=1;
    m->param.control.has_hydraulic_diffusion = true;
    m->param.control.gravity = 0;
    reset_material(*m);
    for (int n=0; n<nn; ++n)
        capacity[n] = m->volume[0] * (n == 0 ? 2 : 1) / NODES_PER_ELEM;

    double_vec &pending = *new double_vec(m->volume);
    m->param.control.has_thermal_diffusion = false;
    m->param.control.has_shear_heating = true;
    m->var.pending_shear_heat = &pending;
    m->param.bc.surface_temperature = 280;
    flags[0] = BOUNDZ1;
    source.assign(ne,2);
    m->var.dt = 0.25;
    update_temperature(m->param,m->var,m->temperature,m->tmp_result);
    #pragma acc wait
    for (double t : m->temperature) check("source-only heating adds just the pending heat",t,274);
    m->param.bc.tbc_value[iboundz1] = 281;
    m->param.bc.has_nondefault_temperature_boundary = true;
    update_temperature(m->param,m->var,m->temperature,m->tmp_result);
    #pragma acc wait
    check("source-only heating honors a configured surface temperature",m->temperature[0],281);
    m->param.bc.tbc_value[iboundz1] = std::numeric_limits<double>::quiet_NaN();
    m->param.bc.has_nondefault_temperature_boundary = false;
    flags[0] = 0;
    source.assign(ne,0);
    m->var.pending_shear_heat = nullptr;
    delete &pending;
    m->param.control.has_shear_heating = false;
    m->param.control.has_thermal_diffusion = true;
    m->param.control.has_thermal_pressurization = true;

    // On two reflected unit simplices (-NDIMS,1,...,1) is an exact
    // lumped heat eigenvector with eigenvalue (NDIMS+1)^2.
    const double lambda = NODES_PER_ELEM * NODES_PER_ELEM;
    const double bound = 1.0 / (2 * NDIMS * NODES_PER_ELEM);
    m->var.dt = 0.9 * bound;
    m->param.control.fixed_dt = m->var.dt;
    for (int n=0; n<nn; ++n) m->temperature[n] = 273 + (n == 0 ? -NDIMS : 1);
    update_temperature(m->param,m->var,m->temperature,m->tmp_result);
    #pragma acc wait
    for (int n=0; n<nn; ++n)
        check("pressurization leaves conduction at one Euler step",
              m->temperature[n],273+(1-lambda*m->var.dt)*(n == 0 ? -NDIMS : 1));

    // One update would reverse this mode in 2D (lambda*dt = 1.125).
    m->var.dt = 1.5 * bound;
    m->param.control.fixed_dt = m->var.dt;
    for (int n=0; n<nn; ++n) m->temperature[n] = 273 + (n == 0 ? -NDIMS : 1);
    update_temperature(m->param,m->var,m->temperature,m->tmp_result);
    #pragma acc wait
    for (int n=0; n<nn; ++n)
        check("fixed conduction step above the bound is split",
              m->temperature[n],273+std::pow(1-lambda*m->var.dt/2,2)*(n == 0 ? -NDIMS : 1));

    const double subcycled_dt = 3.5 * bound;
    const double decay = std::pow(1-lambda*subcycled_dt/4,4);
    m->var.dt = subcycled_dt;
    m->param.control.fixed_dt = m->var.dt;
    for (int n=0; n<nn; ++n) m->temperature[n] = 273 + (n == 0 ? -NDIMS : 1);
    update_temperature(m->param,m->var,m->temperature,m->tmp_result);
    #pragma acc wait
    for (int n=0; n<nn; ++n)
        check("oversized fixed conduction step is subcycled",m->temperature[n],
              273+decay*(n == 0 ? -NDIMS : 1));

    m->param.control.has_darcy_heat_advection = true;
    reset_material(*m);
    for (int n=0; n<nn; ++n) m->temperature[n] = 273 + (n == 0 ? -NDIMS : 1);
    const double_vec start_temperature = m->temperature;
    std::fill(old_temperature.begin(), old_temperature.end(), 273.);
    update_temperature(m->param, m->var, m->temperature, m->tmp_result);
    #pragma acc wait
    check("heat row bound", m->var.thermal_step_limit, bound);
    double heat = 0;
    for (int n=0; n<nn; ++n) {
        check("subcycled heat eigenmode", m->temperature[n], 273 + decay*(n == 0 ? -NDIMS : 1));
        check("thermal pressurization uses the start of the physical step",
              old_temperature[n], start_temperature[n]);
        heat += capacity[n] * (m->temperature[n] - 273);
    }
    check("insulated heat conservation", heat, 0);
    double previous_error = 0;
    for (int steps : {10, 20, 40}) {
        m->var.dt = 0.01 / steps;
        for (int n=0; n<nn; ++n) m->temperature[n] = 273 + (n == 0 ? -NDIMS : 1);
        for (int i=0; i<steps; ++i)
            update_temperature(m->param, m->var, m->temperature, m->tmp_result);
        #pragma acc wait
        const double error = std::abs(m->temperature[0] - (273 - NDIMS*std::exp(-lambda*0.01)));
        if (previous_error > 0) check("heat first-order temporal convergence", previous_error/error > 1.9 && previous_error/error < 2.1, 1);
        previous_error = error;
    }
    // The same invalidation used after remesh/material refresh must rebuild
    // the capacity-dependent bound; it must not be serialized as history.
    double_vec volume_n(nn), mass(nn), hmass(nn), ymass(nn);
    compute_mass(m->param, m->var, 0.01, volume_n, mass, capacity, hmass, ymass, m->tmp_result);
    #pragma acc wait
    check("heat cache invalidated by mass assembly", m->var.thermal_step_limit, 0);
    for (auto& value : capacity) value *= 2;
    flags[0] = BOUNDZ1;
    m->param.bc.surface_temperature = 280;
    m->var.dt = 3.5 * bound;
    update_temperature(m->param, m->var, m->temperature, m->tmp_result);
    #pragma acc wait
    check("heat bound follows changed capacity", m->var.thermal_step_limit, 2*bound);
    check("subcycled prescribed surface temperature", m->temperature[0], 280);
    delete m->var.mat;
    delete m;
}

static void test_heat_remap() {
    std::printf("[Pending heat follows retained material]\n");
    for (int mode = 0; mode < 3; ++mode) {
        auto *m = new Fixture(); build_mesh(*m);
        m->param.control.has_hydraulic_diffusion = false;
        const array_t old_coordinate(m->coord);
        const conn_t old_connectivity(m->connectivity);
        double_vec &energy = *new double_vec(m->var.nelem,0);
        energy[0] = 2; energy[1] = 7;
        m->var.pending_shear_heat = &energy;
        ContentRemap remap(m->param,m->var);
        m->var.nelem = 1;
        m->connectivity.resize(1);
        if (mode == 1)
            for (int n = 0; n < m->var.nnode; ++n)
                for (int d = 0; d < NDIMS; ++d) m->coord[n][d] *= .5;
        if (mode == 2)
            for (int n = 0; n < m->var.nnode; ++n)
                for (int d = 0; d < NDIMS; ++d) m->coord[n][d] += 10;
        m->volume.resize(1);
        compute_volume(m->coord, m->connectivity, m->volume);
        ContentRemap::CellTransfer scalar_transfer;
        int visits = 0;
        if (mode == 1)
            scalar_transfer = [&](int e, const std::vector<CellOverlap>&, double covered, double uncovered,
                                  const double_vec&, std::vector<ContentRemap::PoreOverlap>&) -> std::optional<double> {
                ++visits;
                check("pending heat shares covered volume with scalar remapping", covered, m->volume[e]);
                check("retained target cell has no exterior contribution", uncovered, 0);
                return std::nullopt;
            };
        remap.transfer(m->param, m->var, old_coordinate, old_connectivity, false, scalar_transfer);
        double_vec pressure_change(m->var.nnode, 0);
        remap.restore(m->param,m->var,pressure_change,{});
        check("scalar remapping visits the heated target once", visits, mode == 1 ? 1 : 0);
        check("pending heat uses current cell count",energy.size(),1);
        const double retained = mode == 0 ? 2 : (mode == 1 ? 2*std::pow(.5,NDIMS) : 0);
        check("removed material does not return its heat",energy[0],retained);
        m->var.pending_shear_heat = nullptr;
        delete &energy; delete m;
    }
}

static void test_evolving_porosity_plastic_remap() {
    auto* m = new Fixture(); build_mesh(*m);
    m->param.control.has_hydraulic_diffusion = true;
    m->param.control.porosity_evolution_option = 1;
    bind_fields(*m,273.);
    m->strain.resize(m->var.nelem, 0.);
    m->var.strain = &m->strain;
    double_vec pores(m->var.nelem, 0.);
    m->var.pore_strain = &pores;
    bind_darcy_material(m);
    const array_t old_coordinate(m->coord);
    const conn_t old_connectivity(m->connectivity);
    double_vec plastic(m->var.nelem, 2), pending(m->var.nelem, 3);
    m->var.plastic_pore_content = &plastic;
    m->var.pending_plastic_pore_content = &pending;
    ContentRemap remap(m->param, m->var);
    m->var.nelem = 1;
    m->connectivity.resize(1);
    m->volume.resize(1);
    compute_volume(m->coord, m->connectivity, m->volume);
    remap.transfer(m->param, m->var, old_coordinate, old_connectivity);
    check("evolving porosity remaps plastic content to the current mesh", plastic.size(), 1);
    check("evolving porosity retains plastic content on the old cell", plastic[0], 2);
    check("evolving porosity remaps pending plastic content to the current mesh", pending.size(), 1);
    check("evolving porosity retains pending plastic content on the old cell", pending[0], 3);
    delete m->var.mat; delete m;
}

static void test_fluid_state(bool reject_transfer = false) {
    std::printf("[Finite-density Biot mass and thermodynamic tangents]\n");
    auto* m = new Fixture(); build_mesh(*m);
    bind_fields(*m,273.);
    auto& p=m->param.mat;
    p.nmat=1; p.rheol_type=MatProps::rh_elastic;
    p.rho0={2650}; p.alpha={3e-5}; m->param.ic.porosity={.2}; p.biot_coeff={.6};
    p.bulk_modulus={2e7}; p.shear_modulus={1e7};
    p.visc_exponent={1}; p.visc_coefficient={1};
    p.heat_capacity={1000}; p.therm_cond={1}; p.fluid_bulk_modulus=1e8;
    p.grain_compressibility={1.0/1e8}; p.fluid_rho0=1000; p.fluid_alpha=2e-4;
    p.hydraulic_perm={0}; p.fluid_visc=1e-3;
    double_vec strain(m->var.nelem,0.);
    m->var.pore_strain = &strain;
    p.biot_coeff[0] = .2; // A fixed host has no inverse for a new volume.
    reset_material(*m);
    const double target = reject_transfer ? .21 : std::nextafter(.2,1.);
    const double residual = restore_host_porosity(m->var,0,target);
    check("unrepresentable roundoff is recorded",residual == target-.2,1);
    check("fixed receiver has no strain correction",strain[0],0);
    p.biot_coeff[0] = .6;
    reset_material(*m);
    const MatProps& mat=*m->var.mat;
    check("representable transfer has no residual",restore_host_porosity(m->var,0,.23),0);
    check("receiving porosity from stored strain",mat.existing_porosity(0),.23);
    strain[0] = 0.;
    for (double eps : {-.01,0.,.01})
        for (double theta : {0.,10.,30.}) {
            // Equal constituent moduli give a closed sealed-cell pressure.
            const double pressure=1e8*(std::log((.2*std::exp(2e-4*theta)+
                .4*std::exp(3e-5*theta))/.6)-eps);
            const double t=273+theta;
            const auto state=fluid_state(mat,0,pressure,t,273.,.2,0.,273.,eps);
            const double j=std::exp(eps), mass=j*state.density*state.porosity;
            check("finite EOS sealed mass",mass/200,1);
            auto mass_at=[&](double pp,double tt,double ee) {
                const auto s=fluid_state(mat,0,pp,tt,273.,.2,0.,273.,ee);
                return std::exp(ee)*s.density*s.porosity;
            };
            const double dp=(mass_at(pressure+1000,t,eps)-mass_at(pressure-1000,t,eps))/2000;
            const double dt=(mass_at(pressure,t+.01,eps)-mass_at(pressure,t-.01,eps))/.02;
            const double de=(mass_at(pressure,t,eps+1e-5)-mass_at(pressure,t,eps-1e-5))/2e-5;
            check("mass pressure tangent",dp/(j*state.pressure_slope),1);
            check("mass temperature tangent",dt/(j*state.temperature_slope),1);
            check("Biot mass volume tangent",de/(j*state.density*.6),1);
            const auto anchored=fluid_state(mat,0,pressure,t,273.,state.porosity,pressure,t);
            check("constitutive anchor exact",anchored.porosity==state.porosity,1);
        }
    delete m->var.mat; delete m;
}

static void test_strain_pressure(bool scaled = false) {
    std::printf("[Strain-driven storage, heating and subcycling: %s mass]\n",
                scaled ? "scaled" : "physical");
    auto* m = new Fixture(); build_mesh(*m);
    const int nn=m->var.nnode, ne=m->var.nelem;
    bind_fields(*m,273.01,5e4,999);
    auto& p=m->param.mat;
    p.nmat=1; p.rheol_type=MatProps::rh_elastic;
    p.rho0={2500}; p.alpha={3e-5}; m->param.ic.porosity={.2}; p.biot_coeff={.6};
    p.bulk_modulus={1e9}; p.shear_modulus={1e9};
    p.visc_exponent={1}; p.visc_coefficient={1};
    p.heat_capacity={1}; p.therm_cond={1}; p.fluid_bulk_modulus=2e9;
    p.grain_compressibility={1.0/37e9}; p.fluid_rho0=1000; p.fluid_alpha=2e-4;
    p.hydraulic_perm={0}; p.fluid_visc=1e-3;
    m->param.control.has_hydraulic_diffusion=true;
    m->param.control.has_thermal_pressurization=true;
    m->param.control.is_quasi_static=scaled;
    m->param.control.inertial_scaling=1e5;
    p.visc_min=1e30;
    if (scaled) p.bulk_modulus={2e9};
    reset_material(*m);
    double_vec mass(nn),volume_n(nn),tmass(nn),ymass(nn),rate(nn),old_mean(ne,-2e5);
    auto& hmass=m->hydraulic_mass;
    auto& old_temperature=m->old_temperature;
    auto& vol_rate=m->volume_rate;
    auto& balance=m->balance;
    auto& flags=m->boundary_flags;
    hmass.resize(nn); old_temperature.assign(nn,273);
    vol_rate.resize(ne); balance.resize(5); flags.assign(nn,0);
    m->var.nodal_pressure_storage=&hmass; m->var.bcflag=&flags; m->var.dt=2;
    m->var.edvoldt=&vol_rate; m->var.old_temperature=&old_temperature;
    m->var.fluid_balance=&balance;
    for(int e=0;e<ne;++e) {
        vol_rate[e]=(e+1)*1e-7;
        for(int d=0;d<NDIMS;++d) m->stress[e][d]=1e6;
    }
    compute_mass(m->param,m->var,.01,volume_n,mass,tmass,hmass,ymass,m->tmp_result);
    const double storage=.2/2e9+.4/37e9;
    const double beta=.2*2e-4+.4*3e-5;
    const double heat=beta*(m->temperature[0]-273);
    check("physical pressure capacity",hydraulic_storage(m->param,*m->var.mat,0)/storage,1);
    double expected_total=0;
    double_vec nodal_change(nn,0),nodal_volume(nn,0);
    for(int e=0;e<ne;++e) {
        const double change=(heat-.6*m->var.dt*vol_rate[e])*m->volume[e];
        expected_total+=change;
        for(int j=0;j<NODES_PER_ELEM;++j) {
            const int n=m->connectivity[e][j];
            nodal_change[n]+=change/NODES_PER_ELEM;
            nodal_volume[n]+=m->volume[e]/NODES_PER_ELEM;
        }
    }
    for(int substeps : {1,7}) {
        std::fill(m->pressure.begin(),m->pressure.end(),5e4);
        std::fill(m->pressure_increment.begin(),m->pressure_increment.end(),999);
        m->var.hydro_step_limit=m->var.dt/substeps;
        update_pore_pressure(m->param,m->var,m->pressure,m->pressure_increment,
                             rate,m->tmp_result,m->stress,old_mean);
        #pragma acc wait
        for(int n=0;n<nn;++n) {
            const double dp=nodal_change[n]/(storage*nodal_volume[n]);
            check("physical pressure strain/heating increment",m->pressure[n],5e4+dp);
            check("raw increment reset and integrated once",m->pressure_increment[n],-dp);
        }
        check("physical fluid content",balance[0]/expected_total,1);
        check("physical fluid balance",balance[4]/expected_total,0);
    }
    if (scaled) {
        const double storage_at_node = hmass[0];
        const double limit = m->var.hydro_step_limit;
        compute_mass(m->param,m->var,.02,volume_n,mass,tmass,hmass,ymass,m->tmp_result,false);
        #pragma acc wait
        check("inertia update keeps hydraulic storage",hmass[0]/storage_at_node,1);
        check("inertia update keeps hydraulic step limit",m->var.hydro_step_limit/limit,1);
        for (int e=0;e<ne;++e) m->volume[e] *= 2;
        compute_mass(m->param,m->var,.02,volume_n,mass,tmass,hmass,ymass,m->tmp_result);
        check("mesh volume changes hydraulic storage",hmass[0]/storage_at_node,2);
        check("new hydraulic storage invalidates step limit",m->var.hydro_step_limit,0);
    }
    delete m->var.mat; delete m;
}

static void test_fast_pressure_mode() {
    // Two sealed pairs. K has zero column sums. With F = h C^-1 the
    // nonzero decay rates are k(F_1+F_2), independently of node order.
    const int_vec nodes{1,3,4,6}, columns{1,3,1,3,4,6,4,6};
    const std::vector<std::size_t> row{0,0,2,2,4,6,6,8};
    double_vec weights{100,-100,-100,100,5,-5,-5,5}, scale{100,1,1,1};
    const PressureStencil stencil{nodes,columns,row,weights,scale};
    PressureModes mode;
    double_vec current(7), older(7);
    for (double storage_scale : {100.,80.}) {
        scale[0] = storage_scale;
        const double rate = 100*(storage_scale+1);
        double bound = rate;
        int degree = phi2_chebyshev_degree(bound);
        const bool selected = separate_pressure_modes(stencil,2,false,degree,bound,mode,current,older);
        check("isolated pressure mode selected",selected,1);
        if (!selected) return;
        check("pressure mode seed reuse",mode.reused_seed,storage_scale != 100.);
        check("fast mean pressure response",mode.projections.front().response,(rate+std::expm1(-rate))/(rate*rate));
        check("retained decay rate enclosed",bound >= 10 && bound < rate,1);
        check("constant pressure preserved",mode.left[0]+mode.left[1],0);
        check("sealed pair storage preserved",mode.right[0]/storage_scale+mode.right[1],0);
        check("pressure mode normalization",mode.left[0]*mode.right[0]+mode.left[1]*mode.right[1],1);
        for (int i : nodes) {
            for (auto j = row[i]; j < row[i+1]; ++j) {
                const double remaining = weights[j]-mode.correction[i]*mode.correction[columns[j]];
                check("only fast block removed",remaining,i < 4 ? 0 : weights[j]);
            }
        }
    }
    // Equal largest rates leave no spectral saving, even with a cached seed.
    scale = {1,1,1,1};
    for (int j = 4; j < 8; ++j) weights[j] *= 20;
    double bound = 200;
    int degree = phi2_chebyshev_degree(bound);
    check("repeated pressure rate rejected",separate_pressure_modes(stencil,2,false,degree,bound,mode,current,older),0);
    check("original degree after rejection",degree,phi2_chebyshev_degree(200));
    check("original bound after rejection",bound,200);
}

static void test_overlapping_pressure_modes() {
    // Two edges with shared storage and an independent slow pair.
    // The two nonzero eigenvalues of the path have sum 101(a+b)
    // and product 10200ab. Deflating the first creates a 0-2 link.
    const int_vec nodes{0,1,2,3,4}, columns{0,1,0,1,2,1,2,3,4,3,4};
    const std::vector<std::size_t> row{0,2,5,7,9,11};
    const double a = 1.e4, b = 100;
    const double_vec scale{100,1,100,1,1}, weights{a,-a,-a,a+b,-b,-b,b,5,-5,-5,5};
    const PressureStencil op{nodes,columns,row,weights,scale};
    const double sum = 101*(a+b);
    const double gap = std::sqrt(sum*sum-4*10200*a*b);
    for (bool device : {false,true}) {
        PressureModes modes;
        double_vec current(5), older(5);
        double bound = sum;
        int degree = phi2_chebyshev_degree(bound);
        const bool selected = separate_pressure_modes(op,2,device,degree,bound,modes,current,older);
        check("two pressure modes selected",selected && modes.projections.size() == 2,1);
        if (!selected || modes.projections.size() != 2) continue;
        check("remaining rate of slow pair",bound >= 10 && bound < 11,1);
        double_vec direction(5);
        for (int k = 0; k < 2; ++k) {
            const auto &mode = modes.projections[k];
            const double rate = .5*(sum+(k ? -gap : gap));
            check("path mode mean",mode.response*rate,1+std::expm1(-rate)/rate);
            double mass = 0, dot = 0, norm = 0;
            for (auto j = mode.begin; j < mode.end; ++j) {
                const int n = modes.support[j];
                mass += modes.right[j]/scale[n];
                dot += direction[n]*modes.left[j];
                direction[n] = modes.right[j];
                norm += modes.right[j]*modes.left[j];
            }
            check("path mode storage",mass,0);
            check("path modes orthogonal",dot,0);
            check("path mode unit norm",norm,1);
        }
        const int initial_iterations = modes.power_iterations;
        const int reduced = degree;
        bound = sum;
        degree = phi2_chebyshev_degree(bound);
        check("repeat path split",separate_pressure_modes(op,2,device,degree,bound,modes,current,older),1);
        check("both mode seeds retained",modes.reused_seed && modes.seeds.size() == 2,1);
        check("fewer power iterations",modes.power_iterations < initial_iterations,1);
        check("same repeated path degree",degree,reduced);
        check("original conductance unchanged",weights[1],-a);
    }
}

static void test_pressure_series() {
    // A two-row block needs six multiplies for one triangular product.
    check("no pressure doubling",pressure_doubling_work(2,.5),0);
    check("one pressure doubling",pressure_doubling_work(2,1.),6);
    check("two pressure doublings",pressure_doubling_work(2,2.),18);
    check("three pressure doublings",pressure_doubling_work(2,4.),36);
    // A longer series pays the transform once. Adding a link only
    // changes the three loads in each repeated row product.
    const double work = pressure_series_work(4,2,3,5);
    check("pressure link traffic",pressure_series_work(4,2,3,6)-work,24);
    check("once per series",2*work-pressure_series_work(4,4,3,5),8);
    // Sample between interpolation nodes, including the conserved mode
    // and both parities of the cosine transform.
    const double eps = std::numeric_limits<double>::epsilon();
    for (double bound : {0.01, 1., 10., 100., 1000.}) {
        const int degree = phi2_chebyshev_degree(bound);
        const double a = -std::log(eps), s = std::acosh(1+2*a/bound);
        check("pressure series tail",degree > 0 && 4*std::exp(a-(degree+1)*s)/(a*a) <= eps,1);
        if (degree <= 0) continue;
        double_vec coeff;
        phi2_chebyshev_coefficients(bound,degree,coeff);
        for (int i = 0; i <= 2*degree; ++i) {
            const double z = 1.-double(i)/degree;
            const long double x = .5L*bound*(1-z);
            const long double exact = x == 0 ? .5L : (x+std::expm1(-x))/(x*x);
            double sum = coeff[0], previous = 1., current = z;
            for (int k = 1; k <= degree; ++k) {
                sum += coeff[k]*current;
                const double next = 2*z*current-previous;
                previous = current;
                current = next;
            }
            check("mean pressure mode",std::fabs(sum-exact) < 1.e-12L,1);
        }
    }
}

static void test_fluid_heat_transport() {
    std::printf("[Darcy heat transport, mixed capacity and bounded substeps]\n");
    auto* m = new Fixture(); build_mesh(*m);
    const int nn=m->var.nnode, ne=m->var.nelem;
    bind_fields(*m,300);
    auto& capacity=m->thermal_mass;
    auto& sources=m->heat_source;
    auto& flags=m->boundary_flags;
    capacity.resize(nn); sources.assign(ne,0); flags.assign(nn,0);
    double_vec volume_n(nn),mass(nn),hmass(nn),ymass(nn);
    m->var.tmass=&capacity; m->var.bcflag=&flags; m->var.radiogenic_source=&sources;
    auto& p=m->param.mat;
    p.nmat=1; p.rheol_type=MatProps::rh_elastic;
    p.rho0={2500}; p.alpha={0}; m->param.ic.porosity={.2}; p.biot_coeff={1};
    p.bulk_modulus={1e9}; p.shear_modulus={1e9};
    p.visc_exponent={1}; p.visc_coefficient={1};
    p.heat_capacity={1000}; p.therm_cond={0}; p.fluid_bulk_modulus=2e9;
    p.grain_compressibility={0}; p.fluid_rho0=1200; p.fluid_heat_capacity=4000;
    p.fluid_alpha=0; p.hydraulic_perm={1e-12}; p.fluid_visc=1e-3;
    m->param.control.has_hydraulic_diffusion=true;
    m->param.control.has_thermal_diffusion = true;
    reset_material(*m);
    compute_mass(m->param,m->var,.01,volume_n,mass,capacity,hmass,ymass,m->tmp_result);
    #pragma acc wait
    const double cv=.8*2500*1000+.2*1200*4000;
    check("rock/water thermal capacity without Darcy heat advection",m->var.mat->vol_heat_capacity(0)/cv,1);
    double total_volume=0;
    for(double v:m->volume) total_volume+=v;
    double total_capacity=0;
    for(double v:capacity) total_capacity+=v;
    check("assembled mixed thermal mass",total_capacity/(cv*total_volume),1);
    m->pressure.assign(nn, 0);
    sources.assign(ne, 2.);
    m->var.dt = .01;
    for (bool advect : {false, true}) {
        m->param.control.has_darcy_heat_advection = advect;
        m->temperature.assign(nn, 300.);
        update_temperature(m->param, m->var, m->temperature, m->tmp_result);
        #pragma acc wait
        for (double t : m->temperature)
            check("zero-flow radiogenic heating uses the solid mass",t,300.+.01*.8*2500*2/cv);
    }
    sources.assign(ne, 0.);
    m->param.control.has_thermal_diffusion = false;
    for(double gravity : {0.,10.}) {
        m->param.control.gravity=gravity;
        for(int n=0;n<nn;++n) {
            const auto x=m->coord[n];
            m->pressure[n]=1e5*x[0]+(2e4-1200*gravity)*x[NDIMS-1];
            m->temperature[n]=300+2*x[0]+3*x[NDIMS-1];
        }
        double expected_q[NDIMS];
        double gradient[NDIMS]={};gradient[0]=1e5;gradient[NDIMS-1]=2e4;
        for(int d=0;d<NDIMS;++d) expected_q[d]=-1e-9*gradient[d];
        for(int e=0;e<ne;++e) {
            double q[NDIMS];hydraulic_element_flux(m->param,m->var,e,q);
            for(int d=0;d<NDIMS;++d)
                check("pressure/gravity physical Darcy flux",q[d],expected_q[d]);
        }
        const double_vec before=m->temperature;
        m->var.dt=.25;
        update_temperature(m->param,m->var,m->temperature,m->tmp_result);
        #pragma acc wait
        double energy=0;
        for(int n=0;n<nn;++n) energy+=capacity[n]*(m->temperature[n]-before[n]);
        const double reference=-m->var.dt*1200*4000*(2*expected_q[0]+3*expected_q[NDIMS-1])*total_volume;
        check("integrated affine heat-advection energy",energy/reference,1);
        m->temperature.assign(nn,300);
        m->var.dt=10*m->var.thermal_step_limit;
        update_temperature(m->param,m->var,m->temperature,m->tmp_result);
        #pragma acc wait
        for(double t:m->temperature) check("advection preserves constant temperature",t,300);
        for(int n=0;n<nn;++n) m->temperature[n]=n%2 ? 320:280;
        update_temperature(m->param,m->var,m->temperature,m->tmp_result);
        #pragma acc wait
        for(double t:m->temperature)
            check("advection substeps preserve temperature bounds",t>=280-1e-10&&t<=320+1e-10,1);
    }
    // An inactive mantle-temperature setting cannot drive uniform, static water.
    // Also exercise explicit thermal boundary values that differ from defaults.
    m->param.mesh.zlength=1;
    m->param.bc.surface_temperature=300;
    m->param.bc.mantle_temperature=400;
    m->param.control.gravity=10;
    m->param.control.has_darcy_thermal_buoyancy=true;
    p.fluid_alpha=.001;
    reset_material(*m);
    for (bool fixed_ends : {false,true}) {
        m->param.bc.tbc[iboundz0]=m->param.bc.tbc[iboundz1]=fixed_ends ? 1:0;
        m->param.bc.tbc_value[iboundz0]=360;
        m->param.bc.tbc_value[iboundz1]=320;
        const double slope=fixed_ends ? 40:0;
        const double top=fixed_ends ? 320:300;
        const double weight=1200*10;
        for (int n=0;n<nn;++n) {
            const double z=m->coord[n][NDIMS-1];
            m->temperature[n]=top-slope*z;
            m->pressure[n]=-weight*(1-.001*(top-300))*z-.5*weight*.001*slope*z*z;
        }
        for (int e=0;e<ne;++e) {
            double q[NDIMS];
            hydraulic_element_flux(m->param,m->var,e,q);
            for (int d=0;d<NDIMS;++d)
                check(fixed_ends ? "active thermal boundary conduction at rest":
                                  "inactive thermal boundary hydrostatic rest",q[d]*1e9,0);
        }
    }

    // At zero flow, enabling advection must retain the ordinary conduction
    // operator, including positive off-diagonals on an obtuse simplex. Hold
    // the mixed thermal mass fixed when comparing the two update paths.
    p.fluid_alpha=0; p.therm_cond={10};
    m->param.control.gravity=0;
    m->param.control.has_thermal_diffusion=true;
    m->param.bc.tbc[iboundz0]=m->param.bc.tbc[iboundz1]=0;
    reset_material(*m);
    m->pressure.assign(nn,0);
    for (int n=0;n<nn;++n) {
        m->coord[n][0]-=1.5*m->coord[n][NDIMS-1];
        m->temperature[n]=300+2*m->coord[n][0]+3*m->coord[n][NDIMS-1];
    }
    compute_mass(m->param,m->var,.01,volume_n,mass,capacity,hmass,ymass,m->tmp_result);
    const double_vec initial=m->temperature;
    m->var.dt=1;
    m->param.control.has_darcy_heat_advection=false;
    update_temperature(m->param,m->var,m->temperature,m->tmp_result);
    #pragma acc wait
    const double_vec conduction=m->temperature;
    m->temperature=initial;
    m->param.control.has_darcy_heat_advection=true;
    update_temperature(m->param,m->var,m->temperature,m->tmp_result);
    #pragma acc wait
    for (int n=0;n<nn;++n)
        check("zero-flow heat operator on obtuse elements",m->temperature[n],conduction[n]);
    m->param.ic.porosity = {0.};
    reset_material(*m);
    check("nonporous element retains the solid heat capacity",m->var.mat->vol_heat_capacity(0),2500*1000);
    delete m->var.mat;delete m;
}

static void test_point_sources() {
    std::printf("[Point-source shape weights, signed schedules and intervals]\n");
    auto* m=new Fixture();build_mesh(*m);
    Injection source;
    source.enabled=true;source.num_points=3;
    const double c=1.0/NODES_PER_ELEM;
    source.points_x={c,-c,0};source.points_y={c,-c,0};source.points_z={c,-c,0};
    source.rate={5,-2,7};
    source.start_time={.2,.5,.3};source.end_time={.8,1.2,.7};
    double_vec rate(m->var.nnode,0),integrated(m->var.nnode,0);
    PointSourceOwners owners;
    place_point_sources(source,m->var,owners);
    assemble_point_sources(source,owners,m->var,0,0,1,rate);
    for(int n=0;n<m->var.nnode;++n) {
        const double expected=n==0 ? 2*c+2.8 : n<=NDIMS ? 3*c : -c;
        check("point barycentric rates and shared-node ownership",rate[n],expected);
    }
    const double_vec inflow={1,0,1}, temperature={300,0,400};
    assemble_point_sources(source,owners,m->var,0,0,1,rate,nullptr,&inflow,true);
    for(int n=0;n<m->var.nnode;++n)
        check("active inlet rate bounds partial source windows",rate[n],
              n==0 ? 5*c+7 : n<=NDIMS ? 5*c : 0);
    assemble_point_sources(source,owners,m->var,0,0,1,rate,nullptr,&temperature,true);
    for(int n=0;n<m->var.nnode;++n)
        check("temperature-weighted active inlet rate",rate[n],
              n==0 ? 1500*c+2800 : n<=NDIMS ? 1500*c : 0);
    source.temperature={300,273,400};
    double_vec heat(m->var.nnode,0),separate_rate(m->var.nnode,0),separate_heat(m->var.nnode,0);
    for (bool peak : {false,true}) {
        assemble_point_sources(source,owners,m->var,0,0,1,separate_rate,nullptr,&inflow,peak);
        assemble_point_sources(source,owners,m->var,0,0,1,separate_heat,nullptr,&temperature,peak);
        assemble_point_sources(source,owners,m->var,0,0,1,rate,nullptr,&inflow,peak,&heat,&source.temperature);
        for(int n=0;n<m->var.nnode;++n) {
            check("shared point map preserves inlet volume",rate[n],separate_rate[n]);
            check("shared point map preserves weighted inlet",heat[n],separate_heat[n]);
        }
    }
    assemble_point_sources(source,owners,m->var,0,.81,1.4,rate,nullptr,&inflow,true);
    for(double v:rate) check("inactive inlets do not constrain heat steps",v,0);
    const double breaks[]={0,.13,.47,.81,1.4};
    for(int i=0;i<4;++i) {
        assemble_point_sources(source,owners,m->var,0,breaks[i],breaks[i+1],rate);
        for(int n=0;n<m->var.nnode;++n) integrated[n]+=rate[n]*(breaks[i+1]-breaks[i]);
    }
    double total=0;for(double v:integrated) total+=v;
    check("subintervals conserve signed scheduled amount",total,4.4);
    // The points are fixed in the material: they move with the mesh, away from
    // their configured coordinates.
    for(int n=0;n<m->var.nnode;++n) for(int d=0;d<NDIMS;++d) m->coord[n][d]+=10;
    assemble_point_sources(source,owners,m->var,0,0,1.4,rate);
    for(int n=0;n<m->var.nnode;++n)
        check("point sources move with the mesh",rate[n]*1.4,integrated[n]);
    source.enabled=false;
    place_point_sources(source,m->var,owners);
    assemble_point_sources(source,owners,m->var,0,0,1.4,rate);
    for(double v:rate) check("disabled point source clears derived rates",v,0);
    delete m;
}

static void test_well_screens() {
    std::printf("[Material screen rate through repeated placement]\n");
    Fixture &m = *new Fixture();
    build_mesh(m);
    m.param.control.has_hydraulic_diffusion = true;
    m.param.mat.nmat = 1;
    m.param.mat.visc_exponent = {1};
    m.param.mat.visc_coefficient = {1};
    m.param.ic.porosity = {0.2};
    bind_fields(m, 0);
    reset_material(m);
    BC &bc = m.param.bc;
    bc.num_wells = 1;
    bc.well_z_bottom = {0};
    bc.well_z_top = {1};
    bc.well_rate = {1};
    double_vec &rate = *new double_vec(m.var.nnode, 0);
    m.var.fluid_source = &rate;
    const double first = .125, last = .5;
    const struct { double join_x, join_z; int segments; } cases[] = {
        {.25, .5*(first+last), 2},
        {.125, .25, 2},
        {.125, .5*(first+last), 1},
    };
    for (const auto &test : cases) {
        auto &pieces = m.var.well_pieces;
        pieces.well = {0, 0};
        pieces.element = {0, 0};
        pieces.length = {.5, .5};
        double_vec ends(4*NDIMS, .125);
        ends[NDIMS] = ends[2*NDIMS] = test.join_x;
        ends[2*NDIMS-1] = ends[3*NDIMS-1] = test.join_z;
        ends[4*NDIMS-1] = last;
        double centroid[NDIMS];
        for (int d = 0; d < NDIMS; ++d)
            centroid[d] = .25*(ends[d] + 2*ends[NDIMS+d] + ends[3*NDIMS+d]);
        for (int repeat = 0; repeat < 2; ++repeat) {
            place_well_screens(m.param, m.var, &ends);
            assemble_well_source(m.param, m.var);
            double total = 0, moment[NDIMS] = {};
            for (int n = 0; n < m.var.nnode; ++n) {
                total += rate[n];
                for (int d = 0; d < NDIMS; ++d) moment[d] += rate[n]*m.coord[n][d];
            }
            check("screen rate", total, 1);
            for (int d = 0; d < NDIMS; ++d)
                check("screen rate centroid", moment[d], centroid[d]);
            check("screen pieces", pieces.length.size(), test.segments);
            well_screen_positions(m.var, ends);
        }
    }

    // The two simplices share the horizontal face crossed by the screen.
    for (int i = 0; i < NDIMS; ++i) m.connectivity[1][i] = i;
    std::swap(m.connectivity[1][0], m.connectivity[1][1]);
    m.connectivity[1][NDIMS] = 2*NDIMS;
    bc.well_x = {.2};
    bc.well_y = {.2};
    bc.well_z_bottom = {-.5};
    bc.well_z_top = {.5};
    place_well_screens(m.param, m.var);
    for (int repeat = 0; repeat < 4; ++repeat) {
        check("shared face gives two screen pieces", m.var.well_pieces.length.size(), 2);
        assemble_well_source(m.param, m.var);
        double total = 0, elevation = 0;
        for (int n = 0; n < m.var.nnode; ++n) {
            total += rate[n];
            elevation += rate[n]*m.coord[n][NDIMS-1];
        }
        check("shared-face screen rate", total, 1);
        check("shared-face screen centroid", elevation, 0);
        double_vec ends;
        well_screen_positions(m.var, ends);
        place_well_screens(m.param, m.var, &ends);
    }
    delete &rate; delete m.var.mat; delete &m;
}

// Stress rotation: under a rigid rotation v = Omega x, rotate_stress must give
// dt*(Omega*S - S*Omega), the co-rotational change, for stress and strain alike, and
// many small steps must turn a uniaxial stress with the material.
template <class Tensor>
static void tensor_of(const Tensor& s, double t[NDIMS][NDIMS]) {
#ifdef THREED
    const int ij[NSTR][2] = {{0,0},{1,1},{2,2},{0,1},{0,2},{1,2}};
#else
    const int ij[NSTR][2] = {{0,0},{1,1},{0,1}};
#endif
    for (int k=0; k<NSTR; ++k) t[ij[k][0]][ij[k][1]] = t[ij[k][1]][ij[k][0]] = s[k];
}

static void set_rigid_rotation(Fixture& m, const double omega[NDIMS][NDIMS]) {
    for (int n=0; n<m.var.nnode; ++n)
        for (int i=0; i<NDIMS; ++i) {
            m.vel[n][i] = 0;
            for (int j=0; j<NDIMS; ++j) m.vel[n][i] += omega[i][j] * m.coord[n][j];
        }
}

static void test_stress_rotation() {
    Fixture &m = *new Fixture();
    build_mesh(m);
    tensor_t strain(m.var.nelem);
    // Omega_ij = dv_i/dx_j, antisymmetric; a positive Omega[1][0] turns x toward the next axis.
    double omega[NDIMS][NDIMS] = {};
    const double a = 0.3, b = -0.7, c = 1.1;
    omega[1][0] = a; omega[0][1] = -a;
#ifdef THREED
    omega[2][0] = b; omega[0][2] = -b;
    omega[2][1] = c; omega[1][2] = -c;
#else
    (void)b; (void)c;
#endif
    set_rigid_rotation(m, omega);

#ifdef THREED
    const double s0[NSTR] = {1.0, -2.0, 0.5, 0.3, -0.4, 0.8};
#else
    const double s0[NSTR] = {1.0, -2.0, 0.3};
#endif
    for (int e=0; e<m.var.nelem; ++e)
        for (int k=0; k<NSTR; ++k) { m.stress[e][k] = s0[k]; strain[e][k] = 2*s0[k]; }

    const double dt = 1e-3;
    rotate_stress(m.var, m.stress, strain, dt);
    #pragma acc wait

    double S[NDIMS][NDIMS], expected[NDIMS][NDIMS];
    tensor_of(s0, S);
    for (int i=0; i<NDIMS; ++i)
        for (int j=0; j<NDIMS; ++j) {
            expected[i][j] = S[i][j];
            for (int k=0; k<NDIMS; ++k)
                expected[i][j] += dt * (omega[i][k]*S[k][j] - S[i][k]*omega[k][j]);
        }
    for (int e=0; e<m.var.nelem; ++e) {
        double got[NDIMS][NDIMS], got_strain[NDIMS][NDIMS];
        tensor_of(m.stress[e], got);
        tensor_of(strain[e], got_strain);
        for (int i=0; i<NDIMS; ++i)
            for (int j=i; j<NDIMS; ++j) {
                char what[96];
                std::snprintf(what, sizeof what, "rotation stress[%d] (%d,%d)", e, i, j);
                check(what, got[i][j], expected[i][j]);
                std::snprintf(what, sizeof what, "rotation strain[%d] (%d,%d)", e, i, j);
                check(what, got_strain[i][j], 2*expected[i][j]);
            }
    }

    // A uniaxial x stress turned by +45 degrees from x toward the last axis gains
    // sigma_x,last = +1/2.
    double turn[NDIMS][NDIMS] = {};
    turn[NDIMS-1][0] = 1; turn[0][NDIMS-1] = -1;
    set_rigid_rotation(m, turn);
    for (int k=0; k<NSTR; ++k) m.stress[0][k] = 0;
    m.stress[0][0] = 1;
    const int nstep = 20000;
    const double step = (M_PI/4) / nstep;
    for (int n=0; n<nstep; ++n) rotate_stress(m.var, m.stress, strain, step);
    #pragma acc wait
    double got[NDIMS][NDIMS];
    tensor_of(m.stress[0], got);
    if (std::fabs(got[0][NDIMS-1] - 0.5) < 1e-3 && std::fabs(got[0][0] - 0.5) < 1e-3) ++npass;
    else {
        ++nfail;
        std::printf("FAIL 45-degree rotation: sigma_xx %.6f sigma_x,last %.6f, expected 0.5 and 0.5\n",
                    got[0][0], got[0][NDIMS-1]);
    }
    delete &m;
}

// The activation volume raises the viscosity under compression: exp(P*V/(n*R*T)),
// with P = -(mean stress); in plane strain the mean is of the three normal stresses.
static void test_activation_volume() {
    std::printf("[activation volume]\n");
    MaterialFixture f(MatProps::rh_maxwell, 0.);
    auto& p = f.m->param.mat;
    const double V = 1e-5, R = 8.3144, T = 300.;
    p.visc_activation_volume = {V};
    p.visc_min = 1e-300; p.visc_max = 1e300;
    f.set_material();
    double visc[2];
    const double P[2] = {0., 1e9};
    for (int k=0; k<2; ++k) {
        for (int d=0; d<NDIMS; ++d) f.m->stress[0][d] = -P[k];
        for (int d=NDIMS; d<NSTR; ++d) f.m->stress[0][d] = 0;
        (*f.m->var.stressyy)[0] = -P[k];
        visc[k] = f.m->var.mat->visc(0);
        // Plane strain reads syy: with syy = 0 the pressure is 2P/3, against an in-plane P.
        if (NDIMS == 2 && k == 1) {
            (*f.m->var.stressyy)[0] = 0;
            const double ratio = f.m->var.mat->visc(0) / visc[0];
            const double expected = std::exp(2 * P[1] * V / (3 * R * T));
            if (std::fabs(ratio - expected) <= 1e-12 * expected) ++npass;
            else {
                ++nfail;
                std::printf("FAIL plane-strain activation volume: viscosity ratio %.17g, "
                            "expected %.17g\n", ratio, expected);
            }
        }
    }
    const double ratio = visc[1] / visc[0], expected = std::exp(P[1] * V / (R * T));
    if (std::fabs(ratio - expected) <= 1e-12 * expected) ++npass;
    else {
        ++nfail;
        std::printf("FAIL activation volume: viscosity ratio %.17g, expected %.17g\n", ratio, expected);
    }
}

// The sum of terms over many decades is always the same double: in any order, shared among parts in any
// way, on several threads and on a GPU.
static void test_reproducible_sum() {
    std::printf("[sums that do not depend on the order]\n");
    const int count = max_sum_blocks + 904;   // enough terms for add_terms() to share them among threads
#ifdef _OPENMP
    const int threads = omp_get_max_threads();
    omp_set_num_threads(4);
#endif
    std::vector<double> terms(3*count);
    for (int i=0; i<count; ++i) {
        terms[i] = std::ldexp((i%2 ? -1 : 1)*(1 + i*0.618), (i*37)%400 - 200);
        terms[count+i] = std::ldexp(1 + i*0.618, i%5 - 1074);
        terms[2*count+i] = i == 4321 ? 1e-300 : 0;
    }
    ReproducibleSum forward, parts[3], together[3];
    for (int i=0; i<count; ++i) {
        forward += terms[i];
        parts[(i*7)%3] += terms[count-1-i];
    }
    parts[2] += parts[0];
    parts[2] += parts[1];
    add_terms(together, 3, terms.data(), count);
    check("sum of parts in reverse order", parts[2] == double(forward), 1);
    check("sum of an array", together[0] == double(forward), 1);
    double tiny = 0;   // subnormal terms add up without rounding
    for (int i=0; i<count; ++i) tiny += terms[count+i];
    check("sum of the smallest doubles", together[1] == tiny, 1);
    check("a single term", together[2] == 1e-300, 1);
    forward += 1e-300;
    for (int i=0; i<count; ++i) forward += -terms[i];
    check("the smallest term is left", forward == 1e-300, 1);
    // The largest entry that one term can add to a digit, on both sides of a carry in a merge
    const double large = std::ldexp(std::nextafter(2., 0.), 51);
    int wrong = 0;
    for (int first : {0, 450, 899})
        for (int second : {0, 449, 899}) {
            ReproducibleSum a, b;
            for (int i=0; i<first; ++i) a += large;
            for (int i=0; i<second; ++i) b += large;
            a += b;
            for (int i=0; i<5000; ++i) a += large;
            wrong += a != (first+second+5000)*large;
        }
    std::fill(terms.begin(), terms.end(), large);
    ReproducibleSum full;
    add_terms(&full, 1, terms.data(), 3*count);
    wrong += full != 3*count*large;
    check("sums that overflow no digit", wrong, 0);
    terms[7] = std::numeric_limits<double>::infinity();
    terms[2*count+4321] = std::numeric_limits<double>::quiet_NaN();
    ReproducibleSum invalid[3];
    add_terms(invalid, 3, terms.data(), count);
    check("an infinite term makes its sum invalid", std::isnan(double(invalid[0])), 1);
    check("a sum beside invalid ones", invalid[1] == count*large, 1);
    check("a term that is not a number makes its sum invalid", std::isnan(double(invalid[2])), 1);
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
}

const int portable_functions = 17, portable_samples = 3000;

// Function number f of portable_math.hpp for the arguments x and y; the last one is an eigenvalue from 3x3-C.
#pragma acc routine seq
static double portable_sample(int f, double x, double y)
{
    const double size = std::fabs(x), part = x/(1 + size);
    switch (f) {
    case 0: return portable::exp(x);
    case 1: return portable::expm1(x);
    case 2: return portable::log(size);
    case 3: return portable::log1p(size);
    case 4: return portable::log10(size);
    case 5: return portable::asinh(x);
    case 6: return portable::pow(size, y/100);
    case 7: return portable::cbrt(x);
    case 8: return portable::sin(x);
    case 9: return portable::cos(x);
    case 10: return portable::tan(x);
    case 11: return portable::atan(x);
    case 12: return portable::atan2(y, x);
    case 13: return portable::acos(part);
    case 14: return portable::erf(x);
    case 15: return portable::hypot(x, y, part);
    default: {
        double a[3][3] = {{x, y, part}, {y, y-x, size}, {part, size, 3*y}}, vectors[3][3], values[3];
        dsyevh3(a, vectors, values);
        return values[1] + vectors[0][2];
    }
    }
}

// The bits of these results are the same with every compiler, on a CPU and on a GPU.
static void test_portable_math() {
    std::printf("[elementary functions with the same bits everywhere]\n");
    const char* const names[portable_functions] = {"exp", "expm1", "log", "log1p", "log10", "asinh", "pow",
        "cbrt", "sin", "cos", "tan", "atan", "atan2", "acos", "erf", "hypot",
        "eigenvalues of 3x3-C"};
    const std::uint64_t expected[portable_functions] = {
        0x49c2f6f45b90c2eaULL, 0x7f7e9d3ac69c5d3eULL, 0x4a896af0341af96cULL, 0xb26ba8820657eee8ULL,
        0x9702b384c3ac09abULL, 0x5144f6e105c391f6ULL, 0x5d5104cddd770bf5ULL, 0x8f0f5d9c9833641fULL,
        0xda0d0b4cc8326512ULL, 0x66f538d563051521ULL, 0x4f8f1e22576c3d4eULL, 0xdc9425d8ce382bdbULL,
        0xdd72b8d4942dfe08ULL, 0x98ff72b897205779ULL, 0x42862447cf736b40ULL, 0x8ff399be975daca6ULL,
        0x374d55acc7fc063cULL,
    };
    const int count = portable_functions*portable_samples;
    double_vec x(count), y(count), results(count);
    for (int i=0; i<count; ++i) {
        x[i] = std::ldexp((i%2 ? -1 : 1)*(1 + i*0.618033988749895 - int(i*0.618033988749895)), i%20 - 11);
        y[i] = std::ldexp((i%3 ? 1 : -1)*(1 + i*0.414213562373095 - int(i*0.414213562373095)), i%17 - 8);
    }
    const double* const px = x.data();
    const double* const py = y.data();
    double* const values = results.data();
    for (bool kernel : {false, true}) {
#ifndef ACC
        #pragma omp parallel for if(kernel) default(none) firstprivate(px, py, values, count)
#endif
        #pragma acc parallel loop if(kernel) gang vector deviceptr(px, py, values)
        for (int i=0; i<count; ++i)
            values[i] = portable_sample(i/portable_samples, px[i], py[i]);
        for (int f=0; f<portable_functions; ++f) {
            std::uint64_t hash = 14695981039346656037ULL;
            for (int i=f*portable_samples; i<(f+1)*portable_samples; ++i)
                hash = (hash ^ portable::to_bits(values[i]))*1099511628211ULL;
            if (hash != expected[f])
                std::printf("%s %s: 0x%016llxULL\n", names[f], kernel ? "in a kernel" : "on the host",
                            static_cast<unsigned long long>(hash));
            check(names[f], hash == expected[f], 1);
        }
    }
}

static void test_directional_transport()
{
    std::printf("[rotated Darcy and Fourier transport]\n");
    MaterialFixture f(MatProps::rh_elastic, 0.8);
    auto& m = *f.m;
    const int nn = m.var.nnode, ne = m.var.nelem;
    const int z = NDIMS - 1;
    auto& p = m.param.mat;
    // I + 3*n*n^T for the unit axis n = (0.6, 0, 0.8).
    p.permeability_shapes = p.conductivity_shapes = {{2.08, 1, 2.92, 0, 1.44, 0}};
    p.fluid_rho0 = 1200;
    p.fluid_heat_capacity = 1;
    p.hydraulic_perm = {1e-3}; p.fluid_visc = 1e-3;
    m.param.control.has_thermal_diffusion = true;
    f.set_material();
    m.param.control.gravity = 10;
    double_vec rate(nn, 0), old_mean(ne, 0);
    auto& mass = m.hydraulic_mass; mass.assign(nn, 1);
    auto& source = m.heat_source; source.assign(ne, 0);
    auto& flags = m.boundary_flags; flags.assign(nn, 0);
    m.var.nodal_pressure_storage = m.var.tmass = &mass;
    m.var.bcflag = &flags;
    m.var.radiogenic_source = &source;
    m.var.dt = 0.01;
    for (int n = 0; n < nn; ++n) {
        const double profile = 2*m.coord[n][0] + 3*m.coord[n][z];
        m.pressure[n] = 2e5 + profile - 12000*m.coord[n][z];
        m.temperature[n] = 300 + profile;
    }
    const double_vec initial_temperature = m.temperature;
    double darcy[NDIMS];
    hydraulic_element_flux(m.param, m.var, 0, darcy);
    check("Darcy heat advection uses the cross-axis flux x", darcy[0], -8.48);
    check("Darcy heat advection uses the cross-axis flux z", darcy[z], -11.64);
    update_pore_pressure(m.param, m.var, m.pressure, m.pressure_increment,
                         rate, m.tmp_result, m.stress, old_mean);
    update_temperature(m.param, m.var, m.temperature, m.tmp_result);
    #pragma acc wait
    const double scale = m.var.dt * m.volume[0];
    check("Darcy cross-axis residual x", m.pressure_increment[1], scale * 8.48);
    check("Darcy cross-axis residual z", m.pressure_increment[z+1], scale * 11.64);
    double heat_change = 0, fluid_change = 0;
    for (int n = 0; n < nn; ++n) {
        const double change = initial_temperature[n] - m.temperature[n];
        check("Fourier and Darcy transport use the same tensor projection", change, m.pressure_increment[n]);
        heat_change += change;
        fluid_change += m.pressure_increment[n];
    }
    check("insulated thermal energy balance", heat_change, 0);
    check("sealed fluid balance", fluid_change, 0);

    // At hydrostatic pressure the advection operator must reduce to tensor conduction.
    const double_vec conducted = m.temperature;
    m.temperature = initial_temperature;
    m.param.control.has_darcy_heat_advection = true;
    for (int n = 0; n < nn; ++n) m.pressure[n] = 2e5 - 12000*m.coord[n][z];
    update_temperature(m.param, m.var, m.temperature, m.tmp_result);
    #pragma acc wait
    for (int n = 0; n < nn; ++n)
        check("zero flow retains tensor conduction with Darcy advection", m.temperature[n], conducted[n]);
    m.param.control.has_darcy_heat_advection = false;

    // A single explicit step of this size would increase the temperature variance.
    m.var.dt = 4;
    m.temperature = initial_temperature;
    update_temperature(m.param, m.var, m.temperature, m.tmp_result);
    #pragma acc wait
    double e0 = 0, e1 = 0;
    heat_change = 0;
    for (int n = 0; n < nn; ++n) {
        e0 += std::pow(initial_temperature[n] - 300, 2);
        e1 += std::pow(m.temperature[n] - 300, 2);
        heat_change += m.temperature[n] - initial_temperature[n];
    }
    check("anisotropic thermal subcycling dissipates temperature variance", e1 < e0, 1);
    check("subcycled heat conservation", heat_change, 0);

    // 2D keeps the x-z plane of each shape.
    check("shapes that differ only in yy", shapes_differ({{2, 1, 3, 0, 0.5, 0}, {2, 7, 3, 0, 0.5, 0}}), NDIMS == 3);
    check("shapes that differ in zz", shapes_differ({{2, 1, 3, 0, 0.5, 0}, {2, 1, 4, 0, 0.5, 0}}), 1);
}

#ifndef ACC
static void test_transverse_isotropy()
{
    std::printf("[fixed-axis TI elastic and Maxwell response]\n");
    const TIStiffness c{160, 200, 60, 75, 70};
    const int z = NDIMS - 1;
    const int xz = NDIMS == 2 ? 2 : 4;
    const auto set_dry = [&](MaterialFixture& f) {
        f.m->param.control.has_hydraulic_diffusion = false;
        f.m->param.control.is_using_mixed_stress = false;
        f.m->param.mat.ti_stiffness = {c};
        f.m->param.mat.ti_axes = {{0, 0, 1}};
    };
    for (double sign : {-1., 1.}) {
        MaterialFixture f(MatProps::rh_elastic, 0.);
        set_dry(f);
        auto& p = f.m->param.mat;
        p.ti_axes = {{sign / std::sqrt(2.), 0, sign / std::sqrt(2.)}};
        f.set_material();
        for (int e = 0; e < f.m->var.nelem; ++e)
            f.m->strain_rate[e][xz] = 1.0;
        f.update();
        // At 45 degrees the imposed shear is a normal extension/compression pair.
        check("tilted TI elastic shear", f.m->stress[0][xz],
              0.5 * (c.a + c.c - 2 * c.f) * f.m->var.dt);
    }

    MaterialFixture elastic_f(MatProps::rh_elastic, 0.);
    set_dry(elastic_f);
    elastic_f.set_material();
    for (int e = 0; e < elastic_f.m->var.nelem; ++e) {
        elastic_f.m->strain_rate[e][0] = 1;
        (*elastic_f.div)[e] = 1;
    }
    elastic_f.update();
    const double dt = elastic_f.m->var.dt;
    check("TI C11 normal stress", elastic_f.m->stress[0][0], c.a * dt);
    check("TI C13 axial stress", elastic_f.m->stress[0][z], c.f * dt);
    check("TI C12 transverse stress",
          NDIMS == 2 ? (*elastic_f.yy)[0] : elastic_f.m->stress[0][1],
          (c.a - 2 * c.n) * dt);

    MaterialFixture maxwell_f(MatProps::rh_maxwell, 0.);
    set_dry(maxwell_f);
    auto& p = maxwell_f.m->param.mat;
    p.visc_min = p.visc_max = 100;
    p.ti_viscosity_ratios = {0.25, 0.5, 2};
    auto& model = *maxwell_f.m;
    double_vec power(model.var.nelem, 0), pending(model.var.nelem, 0);
    model.var.shear_heating_rate = &power;
    model.var.pending_shear_heat = &pending;
    model.param.control.has_shear_heating = true;
    maxwell_f.set_material();
    for (int e = 0; e < maxwell_f.m->var.nelem; ++e) {
        auto s = maxwell_f.m->stress[e];
        s[0] = -30;
#ifdef THREED
        s[1] = -70;
        s[3] = 10;
#else
        (*maxwell_f.yy)[e] = -70;
#endif
        s[z] = 100;
        s[xz] = 20;
    }
    maxwell_f.update();
    const auto factor = [dt](double rate) {
        const double q = 0.5 * dt * rate;
        return (1 - q) / (1 + q);
    };
    const double transverse_rate = c.n / 50;
    const double extension_modulus = c.a - c.n + c.c - 2 * c.f;
    const double axial_difference = 150 * factor(extension_modulus / (3 * 200.));
    const double normal_change = (150 - axial_difference) / extension_modulus;
    const double mean = -50 - (c.f - (c.a - c.n)) * normal_change;
    const double transverse = 20 * factor(transverse_rate);
    check("TI axis-containing shear relaxation", maxwell_f.m->stress[0][xz], 20 * factor(c.l / 25));
    check("TI axial relaxation with normal coupling", maxwell_f.m->stress[0][z], mean + axial_difference);
    check("TI transverse normal relaxation", maxwell_f.m->stress[0][0], mean + transverse);
    check("TI transverse normal reaction",
          NDIMS == 2 ? (*maxwell_f.yy)[0] : maxwell_f.m->stress[0][1], mean - transverse);
#ifdef THREED
    check("TI transverse shear relaxation", maxwell_f.m->stress[0][3], 10 * factor(transverse_rate));
#endif
    const double axis_mid = 10 * (1 + factor(c.l / 25));
    const double transverse_mid = 0.5 * (20 + transverse);
    const double extension_mid = 0.5 * (150 + axial_difference);
    double power_ref = axis_mid*axis_mid / 25 + transverse_mid*transverse_mid / 50 +
        extension_mid*extension_mid / (3 * 200);
#ifdef THREED
    power_ref += 0.25 * transverse_mid*transverse_mid / 50;
#endif
    ShearHeatReport report;
    accumulate_shear_heat(model.var, report);
    for (int e = 0; e < model.var.nelem; ++e) {
        check("TI Maxwell power from the three relaxing modes", power[e], power_ref);
        check("TI Maxwell work enters the pending heat", pending[e], dt * power_ref * model.volume[e]);
    }
    const double spherical[3] = {-1e9, -1e9, -1e9};
    maxwell_f.set_principal(spherical);
    maxwell_f.update();
    for (double value : power) check("spherical stress produces no TI Maxwell heat", value, 0);

    MaterialFixture coupled(MatProps::rh_elastic, 0.8);
    coupled.m->param.control.has_poroelastic_pressure_feedback = true;
    coupled.m->param.control.is_using_mixed_stress = false;
    coupled.m->param.mat.ti_stiffness = {c};
    coupled.m->param.mat.ti_axes = {{0, 0, 1}};
    coupled.set_material();
    coupled.update();
    for (int d = 0; d < NSTR; ++d)
        check("TI elastic Biot pressure shift", coupled.m->stress[0][d], d < NDIMS ? -8 : 0);
#ifndef THREED
    check("TI plane-strain Biot pressure shift", (*coupled.yy)[0], -8);
#endif
}

// Stress and viscous power after one update. Material 0 is TI about n,
// material 1 is isotropic with unit viscosity ratios, so giving it the axis n
// or another axis leaves it unchanged. Element 1 holds both materials: with n
// they form one axis group and take the closed form in the axis frame, with
// another axis they form two groups and take the 6 x 6 solve. The scalar
// viscosity times the ratios [0.25, 1, 2] and [1, 1, 1], all scaled by
// ratio_scale, gives the mode viscosities. With unused_ratio, a third material
// on a third axis with that ratio in every mode has no markers.
static std::vector<double> ti_two_material_update(int model, const double axis[3], double viscosity,
                                                  double ratio_scale, double unused_ratio = 0)
{
    const double n[3] = {0.6, 0, 0.8};
    const int z = NDIMS - 1, xz = NDIMS == 2 ? 2 : 4;
    MaterialFixture f(model, 0.);
    auto& m = *f.m;
    auto& p = m.param.mat;
    m.param.control.has_hydraulic_diffusion = false;
    m.param.control.is_using_mixed_stress = false;
    m.param.control.has_shear_heating = true;
    double_vec power(m.var.nelem, 0);
    m.var.shear_heating_rate = &power;
    p.nmat = 2;
    m.param.ic.porosity = {0.2, 0.2};
    for (auto& marks : m.markers) marks = {4, 0};
    m.markers[1] = {1, 3};
    p.ti_axes = {{n[0], n[1], n[2]}, {axis[0], axis[1], axis[2]}};
    p.ti_stiffness = {{160, 200, 60, 75, 70}, {130, 130, 40, 40, 50}};
    p.visc_exponent = {1, 1};
    p.visc_coefficient = {1, 4};
    p.visc_activation_energy = p.visc_activation_volume = {0, 0};
    p.visc_min = p.visc_max = viscosity;
    p.ti_viscosity_ratios = {0.25, 1, 2, 1, 1, 1};
    for (double& ratio : p.ti_viscosity_ratios) ratio *= ratio_scale;
    if (unused_ratio > 0) {
        p.nmat = 3;
        m.param.ic.porosity.push_back(0.2);
        for (auto& marks : m.markers) marks.push_back(0);
        p.ti_axes.push_back({1, 0, 0});
        p.ti_stiffness.push_back({300, 250, 90, 100, 80});
        p.visc_exponent.push_back(1);
        p.visc_coefficient.push_back(1);
        p.visc_activation_energy.push_back(0);
        p.visc_activation_volume.push_back(0);
        p.ti_viscosity_ratios.insert(p.ti_viscosity_ratios.end(), 3, unused_ratio);
    }
    f.set_material();
    for (int e = 0; e < m.var.nelem; ++e) {
        auto s = m.stress[e];
        s[0] = -30;
        s[z] = 100;
        s[xz] = 20;
        m.strain_rate[e][0] = 1;
        m.strain_rate[e][z] = -0.4;
        m.strain_rate[e][xz] = 0.5;
#ifdef THREED
        s[1] = -70;
        s[3] = 10;
        s[5] = -5;
        m.strain_rate[e][3] = 0.3;
        m.strain_rate[e][5] = -0.2;
#else
        (*f.yy)[e] = -70;
#endif
        (*f.div)[e] = 0.6;
    }
    f.update();
    std::vector<double> result;
    for (int e = 0; e < m.var.nelem; ++e) {
        for (int d = 0; d < NSTR; ++d) result.push_back(m.stress[e][d]);
        result.push_back((*f.yy)[e]);
        result.push_back(power[e]);
    }
    return result;
}

static const double ti_axis_n[3] = {0.6, 0, 0.8}, ti_axis_other[3] = {0.8, 0, -0.6};

static void test_ti_solvers_agree()
{
    std::printf("[closed-form and 6 x 6 TI updates]\n");
    for (int model : {MatProps::rh_elastic, MatProps::rh_maxwell}) {
        const auto closed = ti_two_material_update(model, ti_axis_n, 100, 1);
        const auto coupled = ti_two_material_update(model, ti_axis_other, 100, 1);
        for (std::size_t i = 0; i < closed.size(); ++i)
            check(model == MatProps::rh_elastic ? "6 x 6 elastic update matches the closed form"
                                                : "6 x 6 Maxwell update matches the closed form",
                  coupled[i], closed[i]);
    }
}

// A material without markers leaves the stresses of both updates unchanged,
// whatever its viscosity ratios.
static void test_ti_unused_material()
{
    std::printf("[TI material without markers]\n");
    for (const double* axis : {ti_axis_n, ti_axis_other}) {
        const auto used = ti_two_material_update(MatProps::rh_maxwell, axis, 100, 1);
        for (double unused_ratio : {std::ldexp(1.0, -1060), 1e300}) {
            const auto with_unused = ti_two_material_update(MatProps::rh_maxwell, axis, 100, 1, unused_ratio);
            for (std::size_t i = 0; i < used.size(); ++i)
                check(axis == ti_axis_n ? "closed form with an unused material" : "6 x 6 solve with an unused material",
                      with_unused[i], used[i]);
        }
    }
}

// The viscosity 2^1023 with ratios scaled by 2^-1026 gives the mode viscosities
// of the viscosity 1/8 with unit scale, while the reciprocal of each scaled
// ratio exceeds the largest double. Both updates must give the same stresses.
static void test_ti_extreme_viscosity_ratios()
{
    std::printf("[TI viscosity ratios below the reciprocal of the largest double]\n");
    for (const double* axis : {ti_axis_n, ti_axis_other}) {
        const auto plain = ti_two_material_update(MatProps::rh_maxwell, axis, 0.125, 1);
        const auto scaled = ti_two_material_update(MatProps::rh_maxwell, axis, std::ldexp(1.0, 1023),
                                                   std::ldexp(1.0, -1026));
        for (std::size_t i = 0; i < plain.size(); ++i)
            check(axis == ti_axis_n ? "closed form with scaled ratios" : "6 x 6 solve with scaled ratios",
                  scaled[i], plain[i]);
    }
}

static void test_material_anisotropy()
{
    std::printf("[material-specific anisotropy]\n");
    MaterialFixture f(MatProps::rh_maxwell, 0.);
    auto& m = *f.m;
    auto& p = m.param.mat;
    m.param.control.is_using_mixed_stress = false;
    p.nmat = 2;
    m.markers[0] = {4, 0};
    m.markers[1] = {1, 3};
    m.param.ic.porosity = {0.2, 0.2};
    p.ti_axes = {{0, 0, 1}, {1, 0, 0}};
    p.ti_stiffness = {{160, 200, 60, 75, 70}, {110, 280, 40, 50, 45}};
    p.visc_exponent = p.visc_coefficient = {1, 1};
    p.visc_activation_energy = p.visc_activation_volume = {0, 0};
    p.visc_min = p.visc_max = 100;
    p.ti_viscosity_ratios = {0.25, 1, 2, 0.5, 1, 2};
    p.hydraulic_perm = p.therm_cond = {2, 8};
    p.permeability_shapes = p.conductivity_shapes = {{2, 2, 6, 0, 0, 0}, {5, 1, 1, 0, 0, 0}};
    f.set_material();

    const int z = NDIMS - 1, xz = NDIMS == 2 ? 2 : 4;
    for (int e = 0; e < m.var.nelem; ++e) m.stress[e][xz] = 20;
    f.update();
    const double mixed_rate = (0.25*60 + 0.75*40) * (0.25/25 + 0.75/50);
    const double q = 0.5*m.var.dt*mixed_rate;
    check("two-material Maxwell relaxation", m.stress[1][xz], 20*(1-q)/(1+q));

    p.rheol_type = MatProps::rh_elastic;
    f.set_material();
    for (int e = 0; e < m.var.nelem; ++e) {
        m.stress[e][xz] = 0;
        m.strain_rate[e][0] = 1;
        (*f.div)[e] = 1;
    }
    f.update();
    check("single material in a multi-axis model", m.stress[0][0], 160*m.var.dt);
    check("rotated material stiffness averaged in model coordinates",
          m.stress[1][0], (0.25*160 + 0.75*280)*m.var.dt);

    tensor_t slip(m.var.nelem, 0.);
    m.var.slip_eigenstrain = &slip;
    m.var.slip_step_increment = 0.25;
    for (int e = 0; e < m.var.nelem; ++e) {
        slip[e][xz] = 0.02;
        m.strain_rate[e][0] = 0;
        (*f.div)[e] = 0;
    }
    f.update();
    check("prescribed slip subtracts from material-specific TI strain",
          m.stress[1][xz], -0.25*0.02*2*(0.25*60 + 0.75*40));

    double grad[NDIMS]{}, flux[NDIMS];
    grad[0] = 2; grad[z] = 3;
    const MatProps& mat = *m.var.mat;
    mat.conductivity_shape_at(1).apply(grad, mat.k(1), flux);
    check("material-specific Fourier x", flux[0], 2*(0.25*4 + 0.75*40));
    check("material-specific Fourier z", flux[z], 3*(0.25*12 + 0.75*8));
    mat.permeability_shape_at(1).apply(grad, mat.perm(1), flux);
    check("material-specific Darcy x", flux[0], 2/(0.25/4 + 0.75/40));
    check("material-specific Darcy z", flux[z], 3/(0.25/12 + 0.75/8));
    m.markers[1] = {0, 4};
    m.var.mat->refresh_elem_cache();
    mat.permeability_shape_at(1).apply(grad, mat.perm(1), flux);
    check("Darcy tensor follows marker counts", flux[0], 2*40);
}
#endif

// One segment or right triangle in the moved horizontal projection.
// The central peak minus either outer height is an eigenmode.
static void test_surface_interval() {
    auto *m = new Fixture();
    build_mesh(*m);
    auto& v = m->var;
    auto& surf = v.surfinfo;
    auto& c = m->param.control;
    const int n = NODES_PER_FACET;
    c.surface_process_option = 1;
    surf.surf_diff = c.surface_diffusivity = 1;
    surf.diff_ratio_terrig = c.surf_diff_ratio_terrig = 1;
    surf.diff_ratio_marine = c.surf_diff_ratio_marine = 1;
    surf.base_level = 0;
    surf.etop = 1;
    surf.ntop = n;
    surf.top_nodes = new int_vec(n);
    surf.elem_and_nodes = new segment_t(1);
    surf.dh = new double_vec(n,0);
    surf.dhacc = new double_vec(v.nnode,0);
    surf.edvacc_surf = new double_vec(1,0);
    v.etmp = new double_vec(1,0);
    v.connectivity_surface = new conn_t(1);
    for (int i=0; i<n; ++i) {
        (*surf.top_nodes)[i] = (*surf.elem_and_nodes)[0][i] = (*v.connectivity_surface)[0][i] = i;
        surf.support_surf.arr_data.push_back(0);
        surf.support_surf.idx_data.push_back(i);
    }
    surf.support_surf.idx_data.push_back(n);
    surf.support_surf.rebind();
    // The unit segment and right triangle have peak modes of rate 4 and 9.
    // Include both old stability endpoints where the segment failed to decay.
    auto check_mode = [&](double dt, double amplitude) {
        for (int i=0; i<n; ++i) m->coord[i][NDIMS-1] = i == 0 ? 1 : 0;
        v.dt = dt;
        update_surface_topography(m->param,v,m->coord,surf);
        const double contrast = m->coord[0][NDIMS-1] - m->coord[1][NDIMS-1];
        check("surface mode decays without reversal", contrast >= -1e-14 && contrast < 1., true);
        for (int i=0; i<n; ++i) {
            const double expected = (1-amplitude)/n+(i==0 ? amplitude : 0.);
            check("projected diffusion height",m->coord[i][NDIMS-1],expected);
            check("net vertical displacement",(*surf.dh)[i],expected-(i==0 ? 1. : 0.));
        }
        check("surface speed over outer interval",surf.max_surf_vel,(1-amplitude)*(n-1)/(n*dt));
        check("mechanical interval unchanged",v.dt,dt);
    };
    check_mode(.05, 1.-n*n*.05);
#ifdef THREED
    check_mode(.5/3, .25*.25);
    check_mode(1./3, std::pow(.25,4));
    // With B = 12 and dt = .4, five steps damp the mode by (1 - 9*.4/5)^5.
    check_mode(.4, std::pow(.28,5));
    // The equilateral triangle has two nonzero eigenvalues of 6.
    // At dt = .12, using only the trace would force a second step.
    m->coord[2][0] = .5;
    m->coord[2][1] = std::sqrt(.75);
    check_mode(.12, .28);
#else
    check_mode(.45, .01);
    check_mode(.5, 0.);
    check_mode(.625, 1./216.);
    check_mode(1., 0.);
#endif
    delete v.connectivity_surface;
    delete v.etmp;
    delete surf.edvacc_surf;
    delete surf.dhacc;
    delete surf.dh;
    delete surf.elem_and_nodes;
    delete surf.top_nodes;
    delete m;
}

int main(int argc, char** argv) {
    if (argc == 2 && std::strcmp(argv[1],"--reject-pore-transfer") == 0) {
        test_fluid_state(true);
        return 1;
    }
    if(argc==2 && (std::strcmp(argv[1],"--reject-mc-return")==0 ||
                   std::strcmp(argv[1],"--reject-mc-return-pure-2d")==0)) {
        test_rejected_mc_return(NDIMS==2 && std::strcmp(argv[1],"--reject-mc-return-pure-2d")==0);
        return 1;  // check.sh requires status 54 from update_stress
    }
    if(argc==2 && (std::strcmp(argv[1],"--reject-mc-jump")==0 ||
                   std::strcmp(argv[1],"--reject-mc-cap-jump")==0)) {
        test_rejected_jump(std::strcmp(argv[1],"--reject-mc-cap-jump")==0);
        return 1;  // check.sh requires status 54 from update_stress
    }
    if(argc==2 && std::strcmp(argv[1],"--reject-evp-jump")==0) {
        test_rejected_jump(false, MatProps::rh_evp);
        return 1;  // check.sh requires status 54 from update_stress
    }
    if(argc==2 && std::strncmp(argv[1],"--reject-evp-jump-tau=",22)==0) {
        test_rejected_jump(false, MatProps::rh_evp, std::atof(argv[1]+22));
        return 1;  // check.sh requires status 54 from update_stress
    }
    test_heat_remap();
    test_evolving_porosity_plastic_remap();
    test_fluid_state();
    test_point_sources();
    test_well_screens();
    test_pressure_series();
    test_fast_pressure_mode();
    test_overlapping_pressure_modes();
    test_fluid_heat_transport();
    test_strain_pressure();
    test_strain_pressure(true);
    test_thermal_subcycling();
    test_shear_heat_work();
#ifndef THREED
    test_mixed_stress_trace();
#endif
    test_darcy_gravity_limit();
    test_pt_norm();
    test_material_trials();
    test_material_cache();
    test_mixture_tangents();
    test_mixture_energy();
    test_mixed_opening_tangent();
    test_surface_interval();
    test_activation_volume();
    test_reproducible_sum();
    test_portable_math();
    test_directional_transport();
#ifndef ACC
    test_transverse_isotropy();
    test_ti_solvers_agree();
    test_ti_extreme_viscosity_ratios();
    test_ti_unused_material();
    test_material_anisotropy();
#endif
    for(int option : {0,1}) {
        return_mapping_option=option;
        std::printf("[control.iterative_return_mapping_option = %d]\n",option);
        test_mohr_coulomb_returns();
        test_mohr_coulomb_law_returns();
        test_rsf_law_returns();
        test_evp_candidates();
        test_evp_candidates_duvaut_lions();
#ifndef THREED
        test_pure_2d_softening_return();
        test_pure_2d_law_returns();
#endif
    }
    return_mapping_option=0;
#ifdef THREED
    test_tiny_shear_return();
    test_rotated_isotropic_return();
#endif
    test_eigen_scales();
    test_stress_rotation();
    test_constraints();
    test_cancellation();
    test_traction();
    test_platen();
    test_damping();
    test_oblique_wall_damping();
#ifdef THREED
    test_corner_damping();
#endif
    test_body_force();
    test_facet_pressure_moments();
    test_side_wall_above_seafloor();
    std::printf("\n%d passed, %d failed\n", npass, nfail);
    return nfail == 0 ? 0 : 1;
}
