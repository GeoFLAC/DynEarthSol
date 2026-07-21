#include <algorithm>
#include <cmath>
#include <iostream>

#include "constants.hpp"
#include "parameters.hpp"

#include "array2d.hpp"
#include "barycentric-fn.hpp"
#include "geometry.hpp"
#include "sortindex.hpp"
#include "utils.hpp"


void test_barycentric_transformation(Variables &var)
{
    Barycentric_transformation bary(*var.coord, *var.connectivity, *var.volume);

    // drain bary's async ctor kernel before the host-side transform below
    #pragma acc wait

    double p[NDIMS];

    // p is the mid point of element 1
    int e = 1;
    ConstArrayIndirectAccessor coord = var.coord->view_const((*var.connectivity)[e]);
    for (int d=0; d<NDIMS; d++)
        p[d] = coord[0][d] / NODES_PER_ELEM;
    for (int i=1; i<NODES_PER_ELEM; i++)
        for (int d=0; d<NDIMS; d++)
            p[d] += coord[i][d] / NODES_PER_ELEM;

    double q[NDIMS];
    bary.transform(p, e, q);
    print(std::cout, p, NDIMS);
    // should print out "[0.333333, 0.333333]" in 2D
    // or "[0.25, 0.25, 0.25]" in 3D
    print(std::cout, q, NDIMS);
    std::cout << '\n';
}


void test_array2d()
{

    Array2D<int,3> a(10);
    {
        int *r = new int[10*3];
        Array2D<int,3> a(r, 10);
    }
    for (int i=0; i<10; i++) {
        int *b = a[i];
        for (int j=0; j<3; j++)
            b[j] = i+j;
    }

    int *c = a.data();
    for (int i=0; i<10*3; i++) {
        std::cout << *(c+i) << '\n';
    }
}


void test_sortindex()
{
    std::vector<std::size_t> list(10), idx(10);
    std::iota(list.begin(), list.begin()+5, 10);
    std::iota(list.begin()+5, list.end(), 0);

    sortindex(list, idx);

    std::cout << "result ...\n";
    for(int i=0; i<10; ++i) {
        std::cout << list[i] << ", " << idx[i] << '\n';
    }

    std::cout << "sorted ...\n";
    for(int i=0; i<10; ++i) {
        std::cout << i << ": " << list[idx[i]] << '\n';
    }
}


#include "3x3-C/dsyevh3.h"
void test_eigen_decomposition()
{
    // s is a 3x3 tensor, only the upper part is needed.
    double a[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    a[0][0] = 3e4;
    a[1][1] = -1;
    a[2][2] = 3;
    a[0][1] = 2;
    a[0][2] = 4;
    a[1][2] = 2;
    // a[1][0] = a[0][1];
    // a[2][0] = a[0][2];
    // a[2][1] = a[1][2];

    std::cout << "\noriginal matrix:";
    print(std::cout, a[0], 3);
    print(std::cout, a[1], 3);
    print(std::cout, a[2], 3);
    std::cout << "\n";

    // p is eigenvalue, v is eigenvector
    double p[3], v[3][3];

    dsyevh3(a, v, p);

    std::cout << "eigenvalue:";
    print(std::cout, p, 3);
    std::cout << "\neigenvector:";
    print(std::cout, v[0], 3);
    print(std::cout, v[1], 3);
    print(std::cout, v[2], 3);
    std::cout << "\n";

    double ss[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for(int m=0; m<3; m++) {
        //for(int n=0; n<3; n++) { // using this loop to recover whole matrix
        for(int n=m; n<3; n++) { // using this loop to recover upper half matrix
            for(int k=0; k<3; k++) {
                ss[m][n] += v[m][k] * v[n][k] * p[k];
            }
        }
    }
    std::cout << "\nmatrix:";
    print(std::cout, ss[0], 3);
    print(std::cout, ss[1], 3);
    print(std::cout, ss[2], 3);
    std::cout << "\n";

}


void test_principal_stresses3()
{
    /* To run this test, you will have to copy rheology.cxx::principal_stresses3()
     * into this file.
     */

    double a[6] = {0};
    a[0] = 3e4;
    a[1] = -1e-5;
    a[2] = 3;
    a[3] = 2;
    a[4] = 4;
    a[5] = 8;

    std::cout << "\noriginal matrix:";
    print(std::cout, a, 6);
    std::cout << "\n";

    // p is eigenvalue, v is eigenvector
    double p[3], v[3][3];

    principal_stresses3(a, p, v);

    std::cout << "eigenvalue:";
    print(std::cout, p, 3);
    std::cout << "\neigenvector:";
    print(std::cout, v[0], 3);
    print(std::cout, v[1], 3);
    print(std::cout, v[2], 3);
    std::cout << "\n";

    double ss[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for(int m=0; m<3; m++) {
        //for(int n=0; n<3; n++) { // using this loop to recover whole matrix
        for(int n=m; n<3; n++) { // using this loop to recover upper half matrix
            for(int k=0; k<3; k++) {
                ss[m][n] += v[m][k] * v[n][k] * p[k];
            }
        }
    }

    double b[6];
    b[0] = ss[0][0];
    b[1] = ss[1][1];
    b[2] = ss[2][2];
    b[3] = ss[0][1];
    b[4] = ss[0][2];
    b[5] = ss[1][2];

    std::cout << "\nmatrix:";
    print(std::cout, b, 6);
    std::cout << "\n";
}


void test_principal_stresses2()
{
    /* To run this test, you will have to copy rheology.cxx::principal_stresses2()
     * into this file.
     */

    double a[3] = {0};
    a[0] = -3;
    a[1] = 1;
    a[2] = 4;

    std::cout << "\noriginal matrix:";
    print(std::cout, a, 3);
    std::cout << "\n";

    // p is eigenvalue, v is eigenvector
    double p[2], cos2t, sin2t;

    principal_stresses2(a, p, cos2t, sin2t);

    std::cout << "eigenvalue:";
    print(std::cout, p, 2);
    std::cout << "\n"
              << cos2t << ' ' << sin2t << '\n';

    double s[3];

    double dc2 = (p[0] - p[1]) * cos2t;
    double dss = p[0] + p[1];
    s[0] = 0.5 * (dss + dc2);
    s[1] = 0.5 * (dss - dc2);
    s[2] = 0.5 * (p[0] - p[1]) * sin2t;

    std::cout << "\nmatrix:";
    print(std::cout, s, 3);
    std::cout << "\n";
}

int test_mass_scaling()
{
    // CFL invariant of the pseudo-mass scaling (MassScaling in geometry.hpp):
    // dt_elastic must equal the Courant dt of the pseudo wave speed implied by
    // the density compute_mass assembles, including when the xReyn cap binds.
    // Returns the number of failed checks (0 = all pass).
    Param param;
    param.control.inertial_scaling = 1e5;
    param.mesh.zlength = 10e3;

    const double visc_min = 1e17;
    const double vel_bc = 1e-9, vel_global = 3e-9;
    const double bulkm = 50e9, shearm = 30e9;
    const double pwave = bulkm + 4.0/3.0 * shearm;
    const double minl = 500.0;

    int failed = 0;
    auto check = [&failed](bool ok, const char *what) {
        std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << '\n';
        if (!ok) ++failed;
    };

    // legacy path: vbc-based speed, cap disabled
    param.control.strain_inert = 0;
    param.control.xReyn = 0;
    MassScaling s = compute_mass_scaling(param, visc_min, vel_bc, vel_global);
    check(s.speed_mass == vel_bc * param.control.inertial_scaling,
          "legacy: speed_mass = vel_bc * inertial_scaling");
    check(s.speed_atp == vel_global * param.control.inertial_scaling,
          "speed_atp = vel_global * inertial_scaling");
    check(s.rho_cap == 0.0, "rho_cap = 0 when xReyn = 0");

    // strain_inert path: velocity-adaptive speed
    param.control.strain_inert = 1e-4;
    param.control.xReyn = 0.01;
    s = compute_mass_scaling(param, visc_min, vel_bc, vel_global);
    check(s.speed_mass == vel_global / param.control.strain_inert,
          "strain_inert: speed_mass = vel_global / strain_inert");
    check(s.rho_cap == param.control.xReyn * visc_min
                       / (vel_global * param.mesh.zlength),
          "rho_cap = xReyn * visc_min / (vel_global * zlength)");

    // CFL consistency, cap binding (xReyn = 1e-3) and not binding (xReyn = 1),
    // emulating both consumers of MassScaling:
    for (double xReyn : {1e-3, 1.0}) {
        param.control.xReyn = xReyn;
        s = compute_mass_scaling(param, visc_min, vel_bc, vel_global);

        // compute_mass: rho = min(pwave/speed^2, rho_cap)
        double rho = pwave / (s.speed_mass * s.speed_mass);
        if (s.rho_cap > 0) rho = std::min(rho, s.rho_cap);

        // compute_dt: Courant dt of speed_mass, reduced when the cap binds
        double dt = 0.5 * minl / s.speed_mass;
        if (s.rho_cap > 0 && pwave / (s.speed_mass * s.speed_mass) > s.rho_cap)
            dt = std::min(dt, 0.5 * minl / std::sqrt(pwave / s.rho_cap));

        // invariant: dt is the Courant dt of the assembled density
        double dt_required = 0.5 * minl / std::sqrt(pwave / rho);
        bool binds = s.rho_cap < pwave / (s.speed_mass * s.speed_mass);
        check(std::fabs(dt - dt_required) <= 1e-14 * dt_required,
              binds ? "CFL invariant with rho_cap binding"
                    : "CFL invariant with rho_cap not binding");
    }

    std::cout << "test_mass_scaling: " << failed << " failure(s)\n";
    return failed;
}


// Compile with:
//    g++ -std=c++17 tests.cxx 3x3-C/lib3x3.a
//
// int main(int, char**)
// {
//     // test_array2d();
//     // test_sortindex();
//     // test_principal_stresses3();
//     // test_principal_stresses2();
//     // test_mass_scaling();
// }
