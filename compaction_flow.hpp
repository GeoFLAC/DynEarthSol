#ifndef DYNEARTHSOL3D_COMPACTION_FLOW_HPP
#define DYNEARTHSOL3D_COMPACTION_FLOW_HPP

#include "constants.hpp"
#include "parameters.hpp"

// Compaction flow, control.porosity_evolution_option = 3: a fluid at its own pressure moves through the
// pores of a solid that can compact (doc/time-step.md, 2.6). Each element holds a fluid pressure and a
// porosity; the flow follows the mean pressure around each node.

// The largest stable step of the fluid pressure, in s.
double compaction_flow_step_limit(const Param &param, const Variables &var);

// Fluid pressure and porosity over the step, on the mesh and with the volume strain rate that
// the step starts from.
void advance_compaction_flow(const Param &param, const Variables &var);

// After the mesh has moved: each element keeps its liquid volume.
void keep_liquid_volume(const Variables &var);

// The Darcy flux of each element at the present state, in m/s.
void compaction_darcy_flux(const Param &param, const Variables &var, array_t &flux);

#endif
