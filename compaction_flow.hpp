#ifndef DYNEARTHSOL3D_COMPACTION_FLOW_HPP
#define DYNEARTHSOL3D_COMPACTION_FLOW_HPP

#include "parameters.hpp"

// The compaction-flow fluid: master's per-material lists, one value for all materials under compaction flow
// (validate_parameters checks it), so each reader takes entry 0 and keeps its scalar
// arithmetic. Per-element reads come with one porosity field (#157 step 5).
#pragma acc routine seq
inline double cf_rho_f(const Param& p)  { return p.mat.fluid_rho0[0]; }
#pragma acc routine seq
inline double cf_beta_f(const Param& p) { return 1.0 / p.mat.fluid_bulk_modulus[0]; }
#pragma acc routine seq
inline double cf_eta_f(const Param& p)  { return p.mat.fluid_visc[0]; }
#pragma acc routine seq
inline double cf_perm0(const Param& p)  { return p.mat.hydraulic_perm[0]; }
#pragma acc routine seq
inline double cf_n_perm(const Param& p) { return p.mat.permeability_exponent[0]; }

// Compaction flow (McKenzie compaction) flow.
//
// Step 2: the Darcy segregation flux only. Given the element-centered pore pressure
// (var.fluid_pressure) and porosity phi (= var.porosity), compute the buoyancy-driven
// Darcy flux on a staggered grid (pf on elements, projected to nodes; flux back on
// elements), matching the 1-D prototype TwoPhaseFlowModel.py:
//
//     q = -(k/eta_f) * (grad(P_f) + rho_f * g * z_hat)        (prototype line 288)
//
// implemented in the equivalent head form q = -(k/eta_f) * grad(psi), psi = P_f + rho_f*g*z,
// which is exact for linear elements (rho_f constant) and gives q == 0 at the hydrostatic IC.
// k(phi) = hydraulic_perm * phi^permeability_exponent (prototype get_permeability). q is a VECTOR (NDIMS
// components) driven by both the lateral and vertical pore-pressure gradient plus buoyancy;
// the full nodal vector is stored in darcy_flux. The Darcy (segregation) velocity
// darcy_vel = q / phi (intrinsic pore-fluid velocity, prototype vel_d) is also produced.
//
// No porosity evolution, pore-pressure relaxation, mixture-stress coupling or velocity split
// yet — those are later steps. This routine is read-only w.r.t. the mechanical solver, so the
// momentum balance is unchanged (flag-off and flag-on mechanics are identical).
void compute_darcy_flux(const Param& param, const Variables& var,
                        const double_vec& fluid_pressure, const double_vec& porosity,
                        array_t& darcy_flux, array_t& darcy_vel);

// Per element: the compaction viscosity zeta, the compaction pressure P_c and the pf
// attractor pf_target = P_s - P_c.
void compute_compaction(const Param& param, const Variables& var,
                        const double_vec& porosity, const tensor_t& stress,
                        const double_vec& edvoldt,
                        double_vec& zeta, double_vec& compaction, double_vec& pf_target);

// Pore-pressure evolution (prototype PORE PRESSURE EVOLUTION block): explicit forward-Euler step
//   dP_f/dt = -div(q)/S_f + (Pf_target - P_f)/tau,   S_f = phi*beta_f + (1-phi)*beta_s,  tau = S_f*zeta
// where div(q) is the FEM divergence of the element Darcy flux (projected to nodes, then
// differentiated). Updates fluid_pressure in place. Run after compute_darcy_flux + compute_compaction.
void evolve_pore_pressure(const Param& param, const Variables& var,
                          double_vec& fluid_pressure, tensor_t& stress, const array_t& darcy_flux,
                          const double_vec& porosity, const double_vec& zeta,
                          const double_vec& pf_target);

// Porosity (conservative MELT transport, stiff-matrix / magma-dynamics limit):
//   Dphi/Dt = -div(q)   (+ Gamma/rho_s once melt production is added)
// With var.divq = div(q):  porosity[e] -= dt*divq[e], clamped to [porosity_min, porosity_max].
// The DES mesh moves nearly incompressibly (div(v_mix) ~ 0), so melt content evolves purely by the
// Darcy-flux divergence. With sum(div(q)*vol)=0 (no-flux box, conservative surface treatment in
// evolve_pore_pressure) this conserves total melt exactly. The solid-dilation form (1-phi)*div(v_s)
// and the naive flux form -phi*div(v_s)-div(q) both leaked, because their div(v_s) weighting is not
// cancelled by an (absent) advective volume change. Must run AFTER evolve_pore_pressure (needs the
// current, surface-conservative div(q)). The edvoldt argument is now unused. Run once per real step.
void update_porosity(const Param& param, const Variables& var,
                     double_vec& porosity, const double_vec& edvoldt);

void compute_solid_velocity(const Param& param, const Variables& var, array_t& vel_s);
void adjust_mixture_velocity(const Variables& var, array_t& vel);

// The FLUID REFERENCE column (compression-positive pf) at height z. Every site that needs the
// hydrostatic pore pressure calls this one function, so the sites stay bit-equal. Build the
// struct once per caller with cf_datum_setup.
struct CfDatum {
    double rho_f_g = 0.0;    // rho_f * gravity
};
CfDatum cf_datum_setup(const Param& param, const Variables& var);

inline double cf_pf_datum(const CfDatum& d, double z)
{
    return -d.rho_f_g * z;
}

// Compaction-flow boundary conditions, factored out (like apply_vbcs / apply_stress_bcs) so they can be
// re-applied wherever the fields are rebuilt -- notably AFTER REMESHING, which reconstructs fluid_pressure
// via SPR and zeroes the nodal segregation fields without re-imposing these conditions.
//
// apply_darcy_noflux_bc: zero the boundary-normal component of a NODAL segregation field (Darcy
//   velocity darcy_vel or the projected flux q_n). Side walls + base are strict no-flux (q.n = 0);
//   the top free surface is a one-way drainage valve (upward outflow allowed, downward inflow
//   clamped). Called at the end of compute_darcy_flux and inside evolve_pore_pressure.
//
// apply_pf_top_bc: Dirichlet pore pressure on the TOP-surface elements only, pinned to the
//   hydrostatic reference pf = -rho_f*g*z_c. The interior / side walls / base are left unpinned (the
//   no-flux BC keeps them hydrostatic with zero flux). Called at the end of evolve_pore_pressure.
void apply_darcy_noflux_bc(const Variables& var, array_t& vec_n);
void apply_pf_top_bc(const Param& param, const Variables& var, double_vec& fluid_pressure);
#endif
