#ifndef DYNEARTHSOL3D_INPUT_HPP
#define DYNEARTHSOL3D_INPUT_HPP

#include <functional>
#include <string>

struct RunRecords;

// Fills param, and the cfg and defaults of records. reads_frames: this process may read
// the parent frame of a restart (only one does under MPI). share: for an inheriting restart under
// MPI, sends the merged cfg from the process that reads frames, which calls it once that cfg parsed
// and validated, to the others, to which it returns it.
void get_input_parameters(const char*, Param&, RunRecords&, bool reads_frames = true,
                          const std::function<std::string(const std::string&)>& share = nullptr);

// Whether the cfg file sets sim.is_inheriting_frame_cfg = yes; false for a file that does not read,
// which get_input_parameters() then reports.
bool input_inherits_frame_cfg(const char*);

#endif
