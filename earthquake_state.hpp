#ifndef DYNEARTHSOL3D_EARTHQUAKE_STATE_HPP
#define DYNEARTHSOL3D_EARTHQUAKE_STATE_HPP

#include <vector>

#include "parameters.hpp"

// Whether an earthquake is in progress, for its frames and its seismic moment.
struct EarthquakeState {
    bool in_earthquake_mode = false;
    bool allow_earthquake_output = false;   // of this step; no frame saves it
    int last_output_step = 0;
    std::vector<double> cumulative_moment_by_mat;
};

void compute_earthquake_metrics(const Variables&, double& speed, double& plastic_rate);

void init_earthquake_state(const Param& param, EarthquakeState& state);

// Updates var.earthquake, which a run with rate-and-state friction has.
void update_earthquake_tracking(const Param& param, const Variables& var);

#endif
