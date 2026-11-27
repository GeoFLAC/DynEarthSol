#ifndef DYNEARTHSOL3D_POINT_SOURCES_HPP
#define DYNEARTHSOL3D_POINT_SOURCES_HPP

#include "parameters.hpp"

// Where the point sources and well-screen piece ends sit in the material, taken
// on the whole mesh before a remesh: NDIMS per point, 2*NDIMS per piece.
struct SourcePositions {
    double_vec fluid, heat, wells;
};
SourcePositions source_positions(const Variables &var);
// Ordered input coordinates for restart validation, independent of mesh motion.
// Each well stores its horizontal coordinates followed by bottom and top.
SourcePositions configured_source_positions(const Param &param);
// Fix the point sources and well screens in the material of the whole mesh: at
// their configured places, or at the positions taken before a remesh. Then
// assemble the well source on it.
void place_sources(const Param &param, Variables &var, const SourcePositions *at = nullptr);
// The element of the whole mesh holding each point of one set and its barycentric
// weights there: at the configured coordinates, or at positions (NDIMS per point).
void place_point_sources(const Injection &injection, const Variables &var,
                         PointSourceOwners &owners, const double_vec *positions = nullptr, bool porous_only = true);

struct PointSourceBalance {
    long double assembled = 0, requested = 0, magnitude = 0;
    std::size_t contributions = 0;
    void check() const;
};

// Visit each current-mesh contribution once. The rate has volume/time units
// for fluid sources and energy/time units for heat sources; the receiver owns
// conversion to physical inventories.
using PointSourceSink = void (*)(int point, int node, double rate, void *context);
void deposit_point_sources(const Injection &injection, const PointSourceOwners &owners,
                           const Variables &var, double origin, double start, double stop,
                           PointSourceSink sink, void *context,
                           const double_vec *scale = nullptr, bool peak_rate = false);

// Mean source rate over an accepted (possibly subcycled) interval. Positive
// rates supply fluid volume or heat; start and stop are seconds relative to origin.
// scale, if given, multiplies each point's rate (one entry per point).
// An optional second field reuses the same mapping and weights each nodal
// contribution by point_weight; both output totals are checked.
// With balance set, the caller reduces and checks the unweighted total.
// peak_rate bounds the active rate over the interval instead of averaging it;
// use it only for a timestep bound, never for an integrated source amount.
void assemble_point_sources(const Injection &injection, const PointSourceOwners &owners,
                            const Variables &var, double origin, double start, double stop, double_vec &source,
                            PointSourceBalance *balance = nullptr,
                            const double_vec *scale = nullptr, bool peak_rate = false,
                            double_vec *weighted = nullptr, const double_vec *point_weight = nullptr);

#endif
