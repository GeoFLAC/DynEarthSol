#ifndef DYNEARTHSOL3D_IC_HPP
#define DYNEARTHSOL3D_IC_HPP

double get_prem_pressure(double depth);
double get_prem_pressure_modified(double depth);
void initial_stress_state(const Param &param, const Variables &var,
                          tensor_t &stress, double_vec &stressyy, double_vec &old_mean_stress, tensor_t &strain,
                          double &compensation_pressure);
void initial_stress_state_1d_load(const Param &param, const Variables &var,
                          tensor_t &stress, double_vec &stressyy, double_vec &old_mean_stress, tensor_t &strain,
                          double &compensation_pressure);
void initial_porosity_blob(const Param &param, const Variables &var, double_vec &porosity);
void initial_fluid_pressure(const Param &param, const Variables &var,
                            const SurfaceReference &surface, double_vec &fluid_pressure);
void initial_weak_zone(const Param &param, int nelem, const array_t &coord,
                       const conn_t &connectivity, double_vec &plstrain);
void initial_weak_zone(const Param &param, const Variables &var,
                       double_vec &plstrain);
void initial_temperature(const Param &param, const Variables &var,
                         double_vec &temperature, double_vec &radiogenic_source,
                         double &bottom_temperature, MarkerSet &ms, int_vec2D &elemmarkers, const int_vec2D& markers_in_elem);

void initial_friction_coeff(const Param &param, const Variables &var,
                            double_vec &friction_coeff);

void initial_state_variable(const Param &param, const Variables &var,
                            double_vec &state_variable);

#endif
