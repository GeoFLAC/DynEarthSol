#ifndef DES_HYDRAULIC_RESPONSE_HPP
#define DES_HYDRAULIC_RESPONSE_HPP

#include <array>
#include <cmath>
#include <vector>

#include "parameters.hpp"

// Frozen pressure subspace. Rows are local node indices, columns are
// globally numbered candidates shared by both evaluations of phi_2.
struct PressureLink { int rank_local_node, global_column; double value; };

void pressure_components(const Variables &var, const std::vector<std::array<int,2>> &edges,
                         std::vector<int> &parent);
bool mean_pressure_response(int n, double h, const double *capacity, double *response,
                            std::vector<double> &scratch);
int phi2_chebyshev_degree(double bound, double error_share = 1);

struct PressureMatrix {
    int_vec column;
    std::vector<std::size_t> row;
    double_vec weight;
};

// Compact left and right vectors for the two projections. Their
// supports can overlap. Only the starting directions survive a step.
struct PressureModes {
    struct Projection {
        std::size_t begin, end;
        double response, mean_increment;
    };
    std::vector<Projection> projections;
    int_vec support, previous_rows;
    struct Seed { int_vec nodes; double_vec values; };
    std::vector<Seed> seeds;
    double_vec left, right, root_scale, correction;
    std::vector<long double> direction, image;
    PressureMatrix reduced, scratch;
#ifdef USEMPI
    bool uses_shared_rows = false;
#endif
    // If the last cc^T would add too many entries to the sparse matrix,
    // subtract c(c^T x) in each product instead.
    bool has_separate_rank_one_term = false;
    bool reused_seed = false;
    int power_iterations = 0;
};

struct PressureStencil {
    const int_vec &nodes, &column;
    const std::vector<std::size_t> &row;
    const double_vec &weight, &scale;
};

int max_pressure_power_iterations(double diagonal, double remaining, int degree, int visits);
bool separate_pressure_modes(const PressureStencil &stencil, int visits, bool device, int &degree, double &bound,
                            PressureModes &modes, double_vec &current, double_vec &older);
// log2(x) of a positive x, rounded up. It takes the exponent, as std::log2() rounds differently on each host.
inline int ceil_log2(double x) { return std::ilogb(std::nextafter(x,0.))+1; }

// A doubling uses three triangular products except for the last two.
inline double pressure_doubling_work(double n, double bound)
{
    if (!(bound > .5)) return 0;
    const double folds = ceil_log2(2*bound);
    return .5*n*n*(n+1)*(folds == 1 ? 1 : 3*(folds-1));
}

// The cosine transform pairs opposite samples. Each recurrence
// reads a weight, index and unknown per link and updates four row terms.
inline double pressure_series_work(int degree, double stages, double rows, double links)
{
    return degree*(.5*degree+stages*(3*links+4*rows));
}

bool prefer_pressure_series(const std::vector<PressureLink> &coupling, const double_vec &column_by_node,
                            const int_vec &parent, const int_vec &width, double_vec &rows,
                            const double_vec &capacity, double h, int stages, double saved);
void phi2_chebyshev_coefficients(double bound, int degree, double_vec &coef);

#endif
