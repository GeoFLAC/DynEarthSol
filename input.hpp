#ifndef DYNEARTHSOL3D_INPUT_HPP
#define DYNEARTHSOL3D_INPUT_HPP

struct RunRecords;

// Fills param, and the cfg and defaults of records.
void get_input_parameters(const char*, Param&, RunRecords&);

#endif
