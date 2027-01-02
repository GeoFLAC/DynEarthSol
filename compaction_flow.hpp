#ifndef DYNEARTHSOL3D_COMPACTION_FLOW_HPP
#define DYNEARTHSOL3D_COMPACTION_FLOW_HPP

#include <algorithm>

#include "constants.hpp"
#include "parameters.hpp"
#include "matprops.hpp"

// Compaction flow, control.porosity_evolution_option = 3: a fluid at its own pressure moves through the
// pores of a solid that compacts (McKenzie 1984; doc/time-step.md, 2.6, lists the papers). Each element holds a
// fluid pressure pf and a porosity phi; the flow follows the mean pressure around each node. var.stress is the
// stress of the solid itself, var.vel the velocity of the solid. The pair of pressures (Yarushina & Podladchikov
// 2015, with incompressible grains): the solid resists a change of volume with the effective pressure Pe = Pt - pf,
// where Pt = (1-phi)*Ps + phi*pf is the pressure of the mixture and Ps that of the solid.

// The entries of Variables::liquid_balance, in m^3 (m^2 in 2D). Each is a gain, so their sum is the change
// of the liquid volume, the sum of porosity times element volume, since the start of the run.
enum LiquidBalance {
    liquid_inflow,                          // through each side, from x0 to z1
    liquid_expansion = nbdrytypes_hydro,    // as the fluid pressure falls
    liquid_deposition,                      // in the pores that surface processes add or remove
    liquid_restoration,                     // in the rock that crosses a boundary as a remesh, or a step, puts it back
    nliquid_balance
};

// Below this porosity the fluid lets go of the solid: rock without pores has no fluid pressure to feel, and its
// strain opens no pores. The storage stays that of this porosity, as without a floor the step of the
// flow would go to zero. A compromise: beside a porosity of 0.1 it is about 100 times shorter than there.
constexpr double min_connected_porosity = 1e-3;

// The share of the fluid pressure and of the volume strain that solid and fluid exchange.
#pragma acc routine seq
inline double fluid_coupling(double phi)
{
    return std::min(phi / min_connected_porosity, 1.);
}

#pragma acc routine seq
inline double fluid_storage(const Variables &var, int e)
{
    return var.mat->beta_fluid() * std::max((*var.porosity)[e], min_connected_porosity);
}

// What the fluid adds to the bulk modulus while it has no time to flow.
#pragma acc routine seq
inline double undrained_stiffness(const Variables &var, int e)
{
    const double coupling = fluid_coupling((*var.porosity)[e]);
    return coupling * coupling / fluid_storage(var, e);
}

// Turn the stress of the solid in element e into that of the mixture, which the force balance sees.
#pragma acc routine seq
inline void mixture_stress(const Variables &var, int e, double stress[NSTR])
{
    const double phi = (*var.porosity)[e];
    for (int i = 0; i < NSTR; ++i) stress[i] *= 1 - phi;
    for (int d = 0; d < NDIMS; ++d) stress[d] -= phi * (*var.fluid_pressure)[e];
}

// The largest stable step of the fluid pressure, in s.
double compaction_flow_step_limit(const Param &param, const Variables &var);

// Fluid pressure, porosity and liquid balance over the step, on the mesh and with the volume strain rate that
// the step starts from.
void advance_compaction_flow(const Param &param, const Variables &var);

// After update_stress() of the same step, in place of NMD_stress(): the solid takes the mean stress of the pair, from
// its elastic change there, the viscous compaction and the new fluid pressure.
void compact_solid(const Param &param, const Variables &var);

// To be called at each regular frame. Warns if the force balance is far from closed at two in a row: the scaled mass
// is then too large for the solid to follow the fluid. open_frames: such frames so far in a row, zero at first.
void warn_of_open_balance(const Param &param, const Variables &var, int &open_frames);

// The liquid volume of the model.
double liquid_volume(const Variables &var);

struct BoundaryLiquid {
    double top, bottom;
};
// The liquid volume of the elements at the top, and of those at a bottom that each step puts back, else 0, at element
// volumes VOLUME.
BoundaryLiquid boundary_liquid_volume(const Variables &var, const double_vec &volume);

// After the mesh has moved: each element keeps its liquid volume. before: boundary_liquid_volume() before the
// surface processes.
void keep_liquid_volume(const Variables &var, const BoundaryLiquid &before);

// The Darcy flux of each element at the present state, in m/s.
void compaction_darcy_flux(const Param &param, const Variables &var, array_t &flux);

#endif
