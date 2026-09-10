#ifndef DYNEARTHSOL3D_MONITOR_HPP
#define DYNEARTHSOL3D_MONITOR_HPP

#include <string>
#include <vector>

#include "parameters.hpp"

// The tracers' exact reference in the checkpoint mesh; empty when there is none.
struct MonitorCheckpoint {
    double_vec positions;   // NDIMS per point
    int_vec elements;       // containing element, -1 outside the mesh
    double_vec weights;     // NODES_PER_ELEM per point
};

// A restart passes the checkpoint's state; an empty one locates the configured points.
void monitor_initialize(const Param& param, Variables& var, const MonitorCheckpoint& saved);
void monitor_write_if_due(const Param& param, Variables& var);
void monitor_before_remesh(const Param& param, Variables& var);
void monitor_remesh_update(const Param& param, Variables& var);
void monitor_finalize();
MonitorCheckpoint monitor_checkpoint(const Param& param, const Variables& var);


// ---- on-screen status line (sim.info_display_step_interval / sim.info_display_fields) --

// Per-line inputs that live as locals of the main loop rather than in Variables.
struct InfoDisplayContext {
    double min_quality = 1.0;   // this quality-check step's mesh quality; 1.0 = not evaluated
    int    frame = -1;          // Output::last_frame(); -1 = nothing written yet
};

// Comma-joined catalog of field names, for help text and error messages. One source of
// truth: both are built from the table, so neither can go stale as fields are added.
std::string info_display_catalog();

// Resolve sim.info_display_fields ("[name, name, ...]") into field ids. Dies on a
// malformed list or an unknown name -- a typo must never silently drop a field. A name
// that IS in the catalog but whose subsystem is off warns once and is dropped, so one
// cfg fragment can be shared between runs that do and do not enable it.
void info_display_parse(const std::string& spec, const Param& param, std::vector<int>& ids);

// Fold this step into the display window (the *_max / *_min fields). Cheap enough to call
// unconditionally: a handful of scalar comparisons, once per step.
void info_display_accumulate(Variables& var);

// Open a fresh display window at the current state. Called once at time-loop entry so the
// first line's rate excludes initialisation, and after every line that prints.
void info_display_window_reset(Variables& var, int64_t now_ns);

// Print one status line, fields in the configured order, then reopen the window.
void info_display_line(const Param& param, Variables& var,
                       const InfoDisplayContext& ctx);

#endif
