#ifndef DYNEARTHSOL3D_COMPACTION_FLOW_HPP
#define DYNEARTHSOL3D_COMPACTION_FLOW_HPP

#include "constants.hpp"
#include "parameters.hpp"

// Compaction flow, control.porosity_evolution_option = 3: a fluid at its own pressure moves through the
// pores of a solid that can compact (doc/time-step.md, 2.6). Each element holds a fluid pressure and a
// porosity; the flow follows the mean pressure around each node.

// The entries of Variables::liquid_balance, in m^3 (m^2 in 2D). Each is a gain, so their sum is the change
// of the liquid volume, the sum of porosity times element volume, since the start of the run.
enum LiquidBalance {
    liquid_inflow,                          // through each side, from x0 to z1
    liquid_expansion = nbdrytypes_hydro,    // as the fluid pressure falls
    liquid_deposition,                      // in the pores that surface processes add or remove
    liquid_floor,                           // from porosities below zero, set to zero
    nliquid_balance
};

// The largest stable step of the fluid pressure, in s.
double compaction_flow_step_limit(const Param &param, const Variables &var);

// Fluid pressure, porosity and liquid balance over the step, on the mesh and with the volume strain rate that
// the step starts from.
void advance_compaction_flow(const Param &param, const Variables &var);

// The liquid volume of the top elements at element volumes VOLUME.
double top_liquid_volume(const Variables &var, const double_vec &volume);

// After the mesh has moved: each element keeps its liquid volume. before: top_liquid_volume() before the
// surface processes.
void keep_liquid_volume(const Variables &var, double before);

// The Darcy flux of each element at the present state, in m/s.
void compaction_darcy_flux(const Param &param, const Variables &var, array_t &flux);

#endif
