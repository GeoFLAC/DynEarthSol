// A material point with a plane of weakness (weak_plane.hpp) under unconfined plane-strain loading:
// shortened or stretched along x in small steps, with sigma_zz = sigma_xz = 0 and eps_yy = 0. The
// rock around the plane stays elastic. Prints sigma_xx after the last step.
//
// usage: weak_plane_driver beta c phi psi T K G strain steps
//   beta: dip of the plane from x (degree); c, T: Pa; phi, psi: degree; strain: total eps_xx.
// or:    weak_plane_driver return c phi psi T K G sn tau
//   one return from the normal stress sn and shear stress tau on a horizontal plane; prints
//   sn and tau after it.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include "weak_plane.hpp"

static void elastic(double K, double G, const double de[3][3], double s[3][3])
{
    const double trace = de[0][0] + de[1][1] + de[2][2];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            s[i][j] += 2 * G * de[i][j] + (i == j) * (K - 2. / 3 * G) * trace;
}

// The stress after a step from s0 by d_xx, with the free components d_zz and d_xz.
static void step(const WeakPlane& plane, double K, double G, const double s0[3][3],
                 double dxx, double dzz, double dxz, double s[3][3])
{
    const double de[3][3] = {{dxx, 0, dxz}, {0, 0, 0}, {dxz, 0, dzz}};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) s[i][j] = s0[i][j];
    elastic(K, G, de, s);
    double plastic[3];
    weak_plane_return(plane, K, G, s, plastic);
}

int main(int argc, char** argv)
{
    if (argc == 10 && std::string(argv[1]) == "return") {
        const double deg = M_PI / 180;
        WeakPlane plane = {{0, 0, 1}, std::atof(argv[2]), std::tan(std::atof(argv[3]) * deg),
                           std::tan(std::atof(argv[4]) * deg), std::atof(argv[5])};
        const double tau = std::atof(argv[9]);
        double s[3][3] = {{0, 0, tau}, {0, 0, 0}, {tau, 0, std::atof(argv[8])}}, plastic[3];
        weak_plane_return(plane, std::atof(argv[6]), std::atof(argv[7]), s, plastic);
        std::printf("%.17g %.17g\n", s[2][2], std::fabs(s[0][2]));
        return 0;
    }
    if (argc != 10) {
        std::fprintf(stderr, "usage: %s beta c phi psi T K G strain steps\n", argv[0]);
        return 2;
    }
    const double deg = M_PI / 180, beta = std::atof(argv[1]) * deg;
    WeakPlane plane;
    plane.normal[0] = -std::sin(beta); plane.normal[1] = 0; plane.normal[2] = std::cos(beta);
    plane.cohesion = std::atof(argv[2]);
    plane.tan_friction = std::tan(std::atof(argv[3]) * deg);
    plane.tan_dilation = std::tan(std::atof(argv[4]) * deg);
    plane.tension = std::atof(argv[5]);
    const double K = std::atof(argv[6]), G = std::atof(argv[7]);
    const int steps = std::atoi(argv[9]);
    const double dxx = std::atof(argv[8]) / steps;

    double s[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    for (int k = 0; k < steps; ++k) {
        // Newton on (d_zz, d_xz) for sigma_zz = sigma_xz = 0, with a difference Jacobian.
        double x[2] = {-dxx * (K - 2. / 3 * G) / (K + 4. / 3 * G), 0}, trial[3][3];
        for (int it = 0; it < 50; ++it) {
            step(plane, K, G, s, dxx, x[0], x[1], trial);
            const double r[2] = {trial[2][2], trial[0][2]};
            const double scale = std::fabs(trial[0][0]) + plane.cohesion;
            if (std::fabs(r[0]) + std::fabs(r[1]) < 1e-12 * scale) break;
            double J[2][2];
            const double h = 1e-9 * (std::fabs(dxx) + 1e-12);
            for (int c = 0; c < 2; ++c) {
                double y[2] = {x[0], x[1]}, moved[3][3];
                y[c] += h;
                step(plane, K, G, s, dxx, y[0], y[1], moved);
                J[0][c] = (moved[2][2] - r[0]) / h;
                J[1][c] = (moved[0][2] - r[1]) / h;
            }
            const double det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
            x[0] -= (J[1][1] * r[0] - J[0][1] * r[1]) / det;
            x[1] -= (J[0][0] * r[1] - J[1][0] * r[0]) / det;
        }
        step(plane, K, G, s, dxx, x[0], x[1], s);
    }
    std::printf("%.17g\n", s[0][0]);
    return 0;
}
