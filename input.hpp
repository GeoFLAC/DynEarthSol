#ifndef DYNEARTHSOL3D_INPUT_HPP
#define DYNEARTHSOL3D_INPUT_HPP

#include <functional>
#include <iosfwd>
#include <optional>
#include <string>
#include <vector>

struct RunRecords;

// What DES does with the input: a run, or only the check of it, or also the setup of the model. The
// last two write no file.
enum class RunMode { run, validate, dry_run };

struct CommandLine {
    std::string filename;                 // or -h, --help, --list-fields
    std::vector<std::string> overrides;   // every other argument: "--section.key=value", or an error
    std::string output_dir;               // takes the place of the directory in sim.modelname
    RunMode mode = RunMode::run;
};

// Nothing if the arguments do not name one file or one mode.
std::optional<CommandLine> parse_command_line(int argc, const char* const argv[]);
void print_usage(std::ostream&, const std::string& program);

// Fills param, and the cfg and defaults of records. reads_frames: this process may read
// the parent frame of a restart (only one does under MPI). share: for an inheriting restart under
// MPI, sends the merged cfg from the process that reads frames, which calls it once that cfg parsed
// and validated, to the others, to which it returns it.
void get_input_parameters(const CommandLine&, Param&, RunRecords&, bool reads_frames = true,
                          const std::function<std::string(const std::string&)>& share = nullptr);

// Whether the input sets sim.is_inheriting_frame_cfg = yes; false for an input that does not read,
// which get_input_parameters() then reports.
bool input_inherits_frame_cfg(const CommandLine&);

#endif
