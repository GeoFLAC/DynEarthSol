#ifndef DYNEARTHSOL3D_RHEOLOGY_HPP
#define DYNEARTHSOL3D_RHEOLOGY_HPP

#include "matprops.hpp"

#ifndef ACC
void ti_wave_stress(const Variables &var, int e, ElemCacheAccessor strain, double dilation);
#endif

void update_stress(const Param& param , Variables& var, tensor_t& stress, double_vec& stressyy,
                   double_vec& dpressure, double_vec& viscosity, tensor_t& strain, double_vec& plstrain,
                   double_vec& delta_plstrain, tensor_t& strain_rate,
                   const double_vec& ppressure, const double_vec& pending_pressure_drop, const array_t& vel,
                   double_vec& dyn_fric_coeff, double_vec& state_variable,
                   bool trial_reference_geometry = false, bool initial_equilibrium = false);
void refresh_rsf_friction(const Param& param, Variables& var,
                          double_vec& dyn_fric_coeff,
                          const double_vec& state_variable);
// What apply_yield_derivative needs of one call of project_to_yield.
struct YieldProjection {
    bool moved;             // false: the stress was inside, and the derivative is the identity
    int n;                  // principal stresses in the yield test: 2, or 3 (plane strain, 3D)
    int order[3];           // 2D: the index (0, 1 in plane, 2 out of plane) of each sorted one
    double before[3], after[3];   // the principal stresses, ascending
    double jacobian[3][3];  // d after / d before
    double axes[3][3];      // 3D: principal directions as columns; 2D: axes[0] = {cos2t, sin2t}
};

// Moves the cell stress s, with syy its out-of-plane stress in 2D plane strain (else nullptr),
// to the closest stress in the Frobenius norm that meets the Mohr-Coulomb and tension limits
// of st, keeping its principal directions, and records the map's derivative in lin if given.
// Returns how far s lay beyond the limits as a multiple of the shear strength (the largest
// Mohr-circle radius) at its circle's centre; zero or negative means it was inside and is
// unchanged.
double project_to_yield(const MatProps::Strength &st, double *s, double *syy,
                        YieldProjection *lin = nullptr);
// Shift a total-stress yield law by the pore-pressure contribution used by
// the constitutive stress update.
#pragma acc routine seq
inline void apply_pore_pressure_to_strength(MatProps::Strength &strength, double pore_pressure)
{
    if (pore_pressure == 0) return;
    strength.amc -= (strength.anphi - 1) * pore_pressure;
    strength.ten_max -= pore_pressure;
}
// Replaces the stress change h (with hyy as for project_to_yield) by its image under the
// derivative of the projection recorded in lin. The derivative is symmetric in the Frobenius
// inner product, with eigenvalues in [0, 1].
void apply_yield_derivative(const YieldProjection &lin, double *h, double *hyy);

#endif
