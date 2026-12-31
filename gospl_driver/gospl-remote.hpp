#ifndef GOSPL_REMOTE_HPP
#define GOSPL_REMOTE_HPP

// GoSPL in an MPI build of DES (usempi=1 usegospl=1). GoSPL runs in processes of its own, which
// run_coupled.py starts, and these functions reach them through a local socket. So DES loads
// neither Python nor the MPI and HDF5 libraries of GoSPL's environment. Only DES's rank 0 calls them.

#include <string>

typedef int ModelHandle;

// The functions of gospl_extensions.h that the coupling uses, with its arguments and return values.
int initialize_gospl_extensions();
void finalize_gospl_extensions();
ModelHandle create_enhanced_model(const char* config_path);
int destroy_model(ModelHandle handle);
double get_current_time(ModelHandle handle);
double get_time_step(ModelHandle handle);
int apply_elevation_data(ModelHandle handle, const double* coords, const double* elevations,
                         int num_points, int k, double power);
int set_surface_velocity(ModelHandle handle, const double* coords, const double* vx_yr,
                         const double* vy_yr, const double* vz_yr, int num_points, int k, double power);
int run_and_get_erosion(ModelHandle handle, double dt, const double* coords, int num_points,
                        double* erosion, int k, double power);

// Runs Python code on GoSPL's rank 0, or on each of its ranks. Returns 0, or -1 on error.
int run_remote_python(const std::string& source, bool every_rank);

// GoSPL's whole state, in the folder PATH. Saving returns a number above 0 that belongs to the
// state, 0 on error. Loading needs that number and returns whether it succeeded: the folder's mesh
// comes first, before GoSPL reads MESH_FILE, and the rest after.
int save_gospl_state(const std::string& path);
bool load_gospl_mesh(const std::string& path, int state, const std::string& mesh_file);
bool load_gospl_state(const std::string& path, int state);

#endif // GOSPL_REMOTE_HPP
