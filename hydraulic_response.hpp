#ifndef DES_HYDRAULIC_RESPONSE_HPP
#define DES_HYDRAULIC_RESPONSE_HPP

#include <array>
#include <vector>

#include "parameters.hpp"

// Frozen pressure subspace. Rows are local node indices, columns are
// globally numbered candidates shared by both evaluations of phi_2.
struct PressureLink { int rank_local_node, global_column; double value; };

void pressure_components(const Variables &var, const std::vector<std::array<int,2>> &edges,
                         std::vector<int> &parent);
bool mean_pressure_response(int n, double h, const double *capacity, double *response,
                            std::vector<double> &scratch);
int phi2_chebyshev_degree(double bound);
bool prefer_pressure_series(const std::vector<PressureLink> &coupling, const double_vec &column_by_node,
                            const int_vec &parent, const int_vec &width, double_vec &rows,
                            const double_vec &capacity, double h, int stages, double saved);
void phi2_chebyshev_coefficients(double bound, int degree, double_vec &coef);

#endif
