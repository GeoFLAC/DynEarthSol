#ifndef DYNEARTHSOL3D_ATS_OUTPUT_SCHEDULER_HPP
#define DYNEARTHSOL3D_ATS_OUTPUT_SCHEDULER_HPP

#include "earthquake_state.hpp"

class Output;

// With averaged fields, a frame comes only on a mesh check; with sim.is_waiting_for_full_window,
// only on one that ends a full window.
bool output_allowed(const Param& param, const Variables& var);
// catch_up (GVS): due once the next frame's step or time is reached or passed.
// Otherwise the exact step or the first time past it, as explicit output always was; in an
// averaged run, any later step too, for a frame that output_allowed() held back.
bool regular_output_is_due(const Param& param, const Variables& var, int next_regular_frame,
                           bool catch_up);

void handle_ats_output(const Param& param,
                       Variables& var,
                       Output& output,
                       EarthquakeState& state,
                       int& next_regular_frame);

#endif
