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

#ifndef THREED
bool slip_patch_is_in_plane(double strike, double dip, double rake);
#endif

// Cumulative fraction of the slip applied by time (in s): a linear ramp over
// [source.slip_start_time_in_yr, + source.slip_duration_in_yr], a step if the
// duration is 0.
double slip_ramp_fraction(const Param& param, double time);

void write_prescribed_slip_checkpoint(const Param& param, const Variables& var, HDF5Output& output);
void read_prescribed_slip_checkpoint(const Param& param, Variables& var, HDF5Input& input);

// Use the physical endpoints in seconds for the increment shared by the stress trials.
void prepare_prescribed_slip(const Param& param, Variables& var, double step_start_time);
// Rank zero builds or releases the band for the whole mesh under MPI.
void update_prescribed_slip_band(const Param& param, Variables& var, bool build);

#endif
