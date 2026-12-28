#ifndef DYNEARTHSOL3D_INPUT_HPP
#define DYNEARTHSOL3D_INPUT_HPP

struct RunRecords;

// Fills param, and the cfg, defaults and cfg_keys of records.
void get_input_parameters(const char*, Param&, RunRecords&);

// How the defaults of the run that wrote frame differ from those of this executable, one
// "[restart][defaults] ..." line each; empty if they are equal. stored_*: the frame's records;
// own: this run's.
std::string defaults_report(const std::string& frame, const std::string& stored_defaults,
                            const std::string& stored_build, const RunRecords& own);

#endif
