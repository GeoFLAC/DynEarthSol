#ifndef DYNEARTHSOL3D_WEAK_PLANE_HPP
#define DYNEARTHSOL3D_WEAK_PLANE_HPP

#include <algorithm>
#include <cmath>

// A plane of weakness with unit normal `normal` (Jaeger, 1960): cohesion c, tan(phi), tan(psi)
// and tensile strength T (mat.weak_plane_mattypes).
struct WeakPlane {
    double normal[3];
    double cohesion, tan_friction, tan_dilation, tension;
};

// Slip and opening on the plane, on the full stress tensor s (tension positive), after the
// return of the rock itself. The traction on the plane, normal stress sn and shear stress tau,
// must meet
//     f_s = tau + sn tan(phi) - c <= 0   and   f_t = sn - T <= 0.
// Slip gamma along the shear traction m dilates by gamma tan(psi) normal to the plane; an
// opening strains only along n. The stress changes by the isotropic elastic law:
//     ds = -G gamma (m n + n m) - (gamma tan(psi) + opening) ((K - 2G/3) I + 2G n n),
// so tau falls by G gamma and sn by (K + 4G/3) (gamma tan(psi) + opening). As in the return of
// the rock, the bisector of the corner at sn = T decides between the two modes.
// Returns the principal values of the plastic strain in `plastic`, in the plane of n and m
// and 0 across it, and whether the plane yielded.
inline bool weak_plane_return(const WeakPlane& plane, double bulkm, double shearm, double s[3][3],
                              double plastic[3])
{
    const double* n = plane.normal;
    double traction[3], sn = 0;
    for (int i = 0; i < 3; ++i) {
        traction[i] = s[i][0] * n[0] + s[i][1] * n[1] + s[i][2] * n[2];
        sn += traction[i] * n[i];
    }
    double m[3], tau2 = 0;
    for (int i = 0; i < 3; ++i) {
        m[i] = traction[i] - sn * n[i];
        tau2 += m[i] * m[i];
    }
    const double tau = std::sqrt(tau2);
    const double fs = tau + sn * plane.tan_friction - plane.cohesion;
    const double ft = sn - plane.tension;
    plastic[0] = plastic[1] = plastic[2] = 0;
    if (fs <= 0 && ft <= 0) return false;

    const double a1 = bulkm + 4. / 3 * shearm, a2 = bulkm - 2. / 3 * shearm;
    const double pa = std::sqrt(1 + plane.tan_friction * plane.tan_friction) + plane.tan_friction;
    const double corner_tau = plane.cohesion - plane.tension * plane.tan_friction;
    double gamma = 0, opening = 0;
    if (ft > 0 && tau - corner_tau - pa * (sn - plane.tension) <= 0) {
        opening = ft / a1;
    }
    else {
        gamma = fs / (shearm + a1 * plane.tan_dilation * plane.tan_friction);
        gamma = std::min(gamma, tau / shearm);   // slip does not reverse the shear traction
        const double sn_after = sn - a1 * gamma * plane.tan_dilation;
        if (sn_after > plane.tension) opening = (sn_after - plane.tension) / a1;
    }
    if (tau > 0)
        for (int i = 0; i < 3; ++i) m[i] /= tau;
    const double normal_strain = gamma * plane.tan_dilation + opening;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            s[i][j] -= shearm * gamma * (m[i] * n[j] + n[i] * m[j])
                     + normal_strain * ((i == j) * a2 + 2 * shearm * n[i] * n[j]);
    // gamma/2 (m n + n m) + normal_strain n n
    const double radius = std::sqrt(normal_strain * normal_strain + gamma * gamma);
    plastic[0] = 0.5 * (normal_strain + radius);
    plastic[1] = 0.5 * (normal_strain - radius);
    return true;
}

#endif
