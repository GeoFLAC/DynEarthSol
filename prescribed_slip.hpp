#ifndef DYNEARTHSOL3D_PRESCRIBED_SLIP_HPP
#define DYNEARTHSOL3D_PRESCRIBED_SLIP_HPP

#include <string>
#include <vector>

#include "parameters.hpp"

// Prescribed fault slip as an eigenstrain. The slip s of a patch of area A is spread over
// the band of elements whose centroids lie within source.band_halfwidth of the patch
// plane, as the inelastic strain sym(s (x) n) A / V_band, V_band being the band's volume.
// The band's potency is then exactly A sym(s (x) n), whatever the mesh. update_stress()
// removes each step's share of it from the strain increment, so only elastic strain
// loads the stress.
//
// Coordinates: x east, y north, z up (2D: x east, z up). Angles in degrees: strike
// clockwise from north, dip from the horizontal, rake as Aki & Richards; the slip is the
// hanging wall's motion relative to the footwall, and the normal points into the hanging
// wall.

class HDF5Input;
class HDF5Output;

// The patches of source.subfault_filename: one per line, 'x y z strike dip rake slip length
// width' in the model's frame (m, degrees; x, y, z the patch center); '#' starts a comment.
// In 2D y and length are ignored. Dies on a malformed line; rows without slip are skipped.
std::vector<SlipPatch> read_subfault_table(const std::string& filename);

// Area and area times slip must be representable in model units.
bool representable_slip_potency(double length, double width, double slip);

// Length and width (in m) of a rupture of moment magnitude mw and the given rake by
// source.scaling_relation_option 1: Wells and Coppersmith (1994, table 2A), subsurface
// rupture length and down-dip width, for strike-slip, reverse or normal faulting by rake.
void scaling_relation_size(int option, double mw, double rake, double& length, double& width);

// Unit vectors of a patch in (east, north, up): along strike, down dip, the normal into
// the hanging wall, and the hanging wall's slip direction.
void slip_patch_frame(double strike, double dip, double rake,
                      double along_strike[3], double down_dip[3],
                      double normal[3], double slip_dir[3]);

// Cumulative fraction of the slip applied by time (in s): a linear ramp over
// [source.slip_start_time_in_yr, + source.slip_duration_in_yr], a step if the
// duration is 0.
double slip_ramp_fraction(const Param& param, double time);

void write_prescribed_slip_checkpoint(const Param& param, const Variables& var, HDF5Output& output);
void read_prescribed_slip_checkpoint(const Param& param, Variables& var, HDF5Input& input);

// Fraction applied by the step that ends at time and lasts dt. Consecutive steps
// telescope, so they sum to 1 over the ramp, to rounding, whatever dt does.
inline double slip_ramp_increment(const Param& param, double time, double dt)
{
    return slip_ramp_fraction(param, time) - slip_ramp_fraction(param, time - dt);
}

// Called at the start of each step while source.slip_option is on: builds
// var.slip_eigenstrain from the current mesh when this step applies slip and none exists
// (the first ramp step, after a remesh, after a restart from outside the ramp), and frees
// it once the ramp has ended. Under MPI, root does both on its whole mesh and the ranks
// receive their rows.
void prepare_prescribed_slip(const Param& param, Variables& var);

#endif
