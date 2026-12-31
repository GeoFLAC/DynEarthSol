#include <algorithm>
#include <cmath>
#include <limits>

#include "hydraulic_response.hpp"
#include "mpi_simulation.hpp"

// Negative parents denote explicit rows. The last slot carries the
// convergence flag in the same reduction as the compact pressure labels.
void pressure_components(const Variables &var, const std::vector<std::array<int,2>> &edges,
                         std::vector<int> &parent)
{
    const int count = int(parent.size())-1;
    auto root = [&](int i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    do {
        parent[count] = 0;
        for (const auto &edge : edges) {
            if (parent[edge[0]] < 0 || parent[edge[1]] < 0) continue;
            const int i = root(edge[0]), j = root(edge[1]);
            if (i != j) {
                parent[std::min(i,j)] = std::max(i,j);
                parent[count] = 1;
            }
        }
#ifdef USEMPI
        // A merge on another rank can expose a new shared endpoint.
        // Every merge increases a root index, so these passes terminate.
        if (var.mpi && var.mpi->in_kernel()) var.mpi->maximum(parent.data(),count+1);
        else break;
#else
        break;
#endif
    } while (parent[count]);
    for (int i = 0; i < count; ++i)
        if (parent[i] >= 0) parent[i] = root(i);
}

// Average pressure response h C^(-1/2) phi_2(-h C^(-1/2) K C^(-1/2)) C^(-1/2).
// C is the lumped mass tangent, K the frozen P1 mass conductance. Scaling
// and squaring of phi functions (Skaflestad & Wright) keeps the null mode.
bool mean_pressure_response(int n, double h, const double *capacity, double *response,
                            std::vector<double> &scratch)
{
    const int size = n*n;
    scratch.resize(n+std::size_t(4)*size);
    double *scale = scratch.data(), *work = scale+n, *second = work+size;
    double *first = second+size, *exponential = first+size;
    for (int i = 0; i < n; ++i) {
        if (!(capacity[i] > 0 && std::isfinite(capacity[i]))) return false;
        scale[i] = std::sqrt(h/capacity[i]);
    }
    double norm = 0;
    for (int i = 0; i < n; ++i) {
        double row = 0;
        for (int j = 0; j < n; ++j) {
            double &x = response[n*i+j];
            x *= -scale[i]*scale[j];
            row += std::fabs(x);
        }
        if (!std::isfinite(row)) return false;
        norm = std::max(norm,row);
    }
    // The final transfer subtracts the initial flux. Avoid losing more
    // than half the significant digits in a nearly equilibrated patch.
    if (norm*std::sqrt(std::numeric_limits<double>::epsilon()) > 1) return false;
    int folds = 0;
    while (norm > .5) { norm *= .5; ++folds; }
    for (int i = 0; i < size; ++i) response[i] = std::ldexp(response[i],-folds);
    std::fill_n(second,size,0.);
    // Form I + a X phi_2 by sparse rows of the original operator.
    auto affine = [&](double a, const double *b) {
        std::fill_n(work,size,0.);
        for (int i = 0; i < n; ++i) {
            work[n*i+i] = 1;
            for (int j = 0; j < n; ++j) {
                const double x = a*response[n*i+j];
                if (x == 0) continue;
                for (int k = 0; k < n; ++k) work[n*i+k] += x*b[n*j+k];
            }
        }
    };
    // Horner form at norm <= 1/2. The tail starts at (1/2)^13 / 15!.
    for (int i = 0; i < size; i += n+1) second[i] = 1;
    for (int k = 14; k >= 3; --k) {
        affine(1./k,second);
        std::swap(second,work);
    }
    for (int i = 0; i < size; ++i) second[i] *= .5;
    // Form phi_1 and exp at the scaled argument before doubling. Using
    // I+X phi_2(X) at large X amplifies cancellation across storage scales.
    affine(1.,second);
    std::swap(first,work);
    auto square = [&](const double *a, const double *b) {
#if defined(_OPENMP) && !defined(ACC)
        // Reuse the scaled operator after the last affine product.
        // B^T gives adjacent SIMD lanes independent dots in the same
        // summation order, including any roundoff in B.
        for (int k = 0; k < n; ++k)
            for (int j = 0; j < n; ++j) response[n*k+j] = b[n*j+k];
        for (int i = 0; i < n; ++i) {
            double *row = work+n*i;
            std::fill_n(row,i+1,0.);
            for (int k = 0; k < n; ++k) {
                const double x = a[n*i+k];
                const double *col = response+n*k;
                #pragma omp simd
                for (int j = 0; j <= i; ++j) row[j] += x*col[j];
            }
            for (int j = 0; j < i; ++j) work[n*j+i] = row[j];
        }
#else
        // Without OpenMP SIMD the host can stream both rows directly.
        for (int i = 0; i < n; ++i)
            for (int j = 0; j <= i; ++j) {
                double value = 0;
                for (int k = 0; k < n; ++k) value += a[n*i+k]*b[n*j+k];
                work[n*i+j] = work[n*j+i] = value;
            }
#endif
    };
    if (folds > 1) {
        affine(1.,first);
        std::swap(exponential,work);
    }
    for (int k = 0; k < folds; ++k) {
        square(first,first);
        for (int i = 0; i < size; ++i) second[i] = .5*second[i]+.25*work[i];
        if (k+1 == folds) break;
        square(exponential,first);
        for (int i = 0; i < size; ++i) first[i] = .5*(first[i]+work[i]);
        if (k+2 == folds) continue;
        square(exponential,exponential);
        std::swap(exponential,work);
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            response[n*i+j] = second[n*i+j]*scale[i]*scale[j];
    return true;
}

// For f(z) = phi_2(B(z-1)/2), each Chebyshev coefficient is
// nonnegative: integrate (1-t) exp(-Bt/2) exp(Btz/2) and use the
// cosine expansion of exp (DLMF 10.35.2). Interpolation at extrema
// aliases each omitted mode to one bounded mode. Thus the error
// is at most twice the tail. Since T_k(cosh s) >= exp(ks)/2,
// error <= 4 f(cosh s) exp(-(m+1)s) for degree m.
// At a = B(cosh s-1)/2, f(cosh s) < exp(a)/a^2.
int phi2_chebyshev_degree(double bound, double error_share)
{
    const double eps = std::numeric_limits<double>::epsilon();
    if (!(bound > 0 && bound*std::sqrt(eps) <= 1)) return 0;
    const double log_inverse_epsilon = -portable::log(eps);
    // acosh(1+u)
    const double u = 2*log_inverse_epsilon/bound;
    const double ellipse_log_radius = portable::log1p(u+std::sqrt(u)*std::sqrt(u+2));
    if (!std::isfinite(ellipse_log_radius)) return 0;
    const double log_bound = 2*log_inverse_epsilon+portable::log(4/(error_share*log_inverse_epsilon*log_inverse_epsilon));
    return std::max(1,int(std::ceil(log_bound/ellipse_log_radius))-1);
}

// Price both evaluations of phi_2 on the same principal submatrix.
bool prefer_pressure_series(const std::vector<PressureLink> &coupling, const double_vec &column_by_node,
                            const int_vec &parent, const int_vec &width, double_vec &rows,
                            const double_vec &capacity, double h, int stages, double saved)
{
    std::fill(rows.begin(),rows.end(),0.);
    std::size_t links = 0;
    for (const auto &a : coupling) {
        const int r = int(column_by_node[a.rank_local_node]);
        if (r < 0 || parent[r] < 0) continue;
        rows[r] += std::fabs(a.value);
        ++links;
    }
    // A root is the largest column in its component. Its row can
    // accumulate the component maximum after scaling all rows.
    int active = 0;
    for (std::size_t i = 0; i < width.size(); ++i)
        if (parent[i] >= 0) rows[i] *= h/capacity[active++];
    double norm = 0, dense = 0;
    for (std::size_t i = 0; i < width.size(); ++i) {
        if (parent[i] < 0) continue;
        auto &bound = rows[parent[i]];
        bound = std::max(bound,rows[i]);
        if (!width[i] || !(bound > .5)) continue;
        norm = std::max(norm,bound);
        dense += pressure_doubling_work(width[i],bound);
    }
    const int degree = phi2_chebyshev_degree(norm);
    if (!degree || degree*(degree+double(stages)*active) > saved) return false;
    return pressure_series_work(degree,stages,active,links) < dense;
}

// Time-averaged response phi_2(-x) for a nonnegative decay rate times the interval.
static double mean_pressure_factor(double x)
{
    if (x >= .5) return (x+portable::expm1(-x))/(x*x);
    double term = .5, sum = term;
    for (int k = 3; ; ++k) {
        term *= -x/k;
        if (sum+term == sum) return sum;
        sum += term;
    }
}

void phi2_chebyshev_coefficients(double bound, int degree, double_vec &coef)
{
    // DCT-I at the extrema. Reuse the cosine samples at all orders.
    double_vec cosine(2*degree), value(degree+1);
    for (int j = 0; j < degree; ++j) cosine[j] = portable::cos(M_PI*j/degree);
    cosine[degree] = -1;
    for (int j = 1; j < degree; ++j) cosine[2*degree-j] = cosine[j];
    for (int j = 0; j <= degree; ++j) {
        const double x = .5*bound*(1-cosine[j]);
        value[j] = mean_pressure_factor(x);
    }
    // Pair the samples at z and -z. Even modes use the sum,
    // odd modes the difference. The midpoint occurs only once.
    for (int j = 0; 2*j < degree; ++j) {
        const double left = value[j], right = value[degree-j];
        value[j] = left+right;
        value[degree-j] = left-right;
    }
    coef.resize(degree+1);
    // Anchor the conserved mode at phi_2(0) = 1/2.
    coef[0] = .5;
    for (int k = 1; k <= degree; ++k) {
        const bool odd = k%2;
        double sum = .5*value[odd ? degree : 0];
        if (degree%2 == 0 && !odd)
            sum += k%4 == 0 ? value[degree/2] : -value[degree/2];
        int i = k;
        for (int j = 1; 2*j < degree; ++j) {
            sum += value[odd ? degree-j : j]*cosine[i];
            i += k;
            if (i >= 2*degree) i -= 2*degree;
        }
        coef[k] = (k == degree ? 1. : 2.)*sum/degree;
        coef[0] -= coef[k];
    }
}

int max_pressure_power_iterations(double diagonal, double remaining, int degree, int visits)
{
    if (!(remaining > 0 && remaining < diagonal)) return 0;
    const int reduced = phi2_chebyshev_degree(remaining,.5);
    if (!reduced || reduced >= degree) return 0;

    // A normalized power sweep also scales, normalizes and compares
    // vectors. Reserve two products for the residual and three for bounds.
    const double budget = .5*visits*(degree-reduced)-5;
    const double estimate = portable::log(std::numeric_limits<double>::epsilon())/portable::log(remaining/diagonal);
    return estimate < budget ? int(std::min(budget,double(std::numeric_limits<int>::max()))) : 0;
}

namespace {

// S = sqrt(F) K sqrt(F), F = h C^-1. The largest diagonal supplies a
// trial direction. Removing its row and column bounds lambda_2 from
// above by interlacing. The remaining row sums need no extra search.
int pressure_mode_search_budget(const PressureStencil &a, int visits, int degree, double_vec &root, int &peak)
{
    double diagonal = 0;
    for (std::size_t i = 0; i < a.nodes.size(); ++i) {
        const int n = a.nodes[i];
        root[n] = std::sqrt(a.scale[i]);
        for (auto j = a.row[n]; j < a.row[n+1]; ++j) {
            if (a.column[j] != n) continue;
            const double value = a.scale[i]*a.weight[j];
            if (value > diagonal) {
                diagonal = value;
                peak = n;
            }
            break;
        }
    }
    if (!(diagonal > 0 && std::isfinite(diagonal))) return 0;

    double remaining = 0;
    for (int n : a.nodes) {
        if (n == peak) continue;
        double sum = 0;
        for (auto j = a.row[n]; j < a.row[n+1]; ++j) {
            const int c = a.column[j];
            if (c != peak) sum += std::fabs(a.weight[j])*root[c];
        }
        remaining = std::max(remaining,root[n]*sum);
    }
    return max_pressure_power_iterations(diagonal,remaining,degree,visits);
}

template <class Real, class Vector>
Real symmetric_product(const PressureStencil &a, const double_vec &root, const Vector &x, int n)
{
    Real sum = 0;
    for (auto j = a.row[n]; j < a.row[n+1]; ++j) {
        const int c = a.column[j];
        sum += Real(a.weight[j])*root[c]*x[c];
    }
    return root[n]*sum;
}

// The seed may be sparse. Apply the complete operator twice before
// accepting it, so neither sparsification nor reuse bypasses the residual.
bool append_pressure_mode(const PressureStencil &a, PressureModes &mode, const double_vec &seed,
                          double &remaining_error_budget)
{
    const auto &root = mode.root_scale;
    auto &x = mode.direction;
    auto &product = mode.image;
    x.resize(root.size());
    product.resize(root.size());
    long double norm = 0;
    for (int n : a.nodes) {
        x[n] = symmetric_product<long double>(a,root,seed,n);
        norm += x[n]*x[n];
    }
    if (!(norm > 0 && std::isfinite(norm))) return false;
    norm = std::sqrt(norm);
    for (int n : a.nodes) x[n] /= norm;
    long double theta = 0;
    for (int n : a.nodes) {
        product[n] = symmetric_product<long double>(a,root,x,n);
        theta += x[n]*product[n];
    }
    if (!(theta > 0 && std::isfinite(theta))) return false;
    long double residual2 = 0;
    for (int n : a.nodes) {
        const long double r = product[n]-theta*x[n];
        residual2 += r*r;
    }
    // Duhamel bounds the cross term, second-order remainder and the
    // rank-one change of the orthogonal block of phi_2 respectively.
    const auto error = std::sqrt(residual2)/(2*theta)+residual2/24+residual2/(6*theta);
    if (!(error <= remaining_error_budget)) return false;
    remaining_error_budget -= double(error);

    const double rate = double(theta), divisor = std::sqrt(rate);
    const auto begin = mode.support.size();
    mode.correction.resize(x.size());
    for (int n : a.nodes) {
        mode.correction[n] = (product[n]/divisor)/root[n];
        if (!product[n] && !x[n]) continue;
        mode.support.push_back(n);
        mode.right.push_back(root[n]*x[n]);
        mode.left.push_back(x[n]/root[n]);
        if (!std::isfinite(mode.left.back()) || !std::isfinite(mode.right.back()) ||
            !std::isfinite(mode.correction[n])) return false;
    }
    const double response = mean_pressure_factor(rate);
    if (!std::isfinite(response)) return false;
    mode.projections.push_back({begin,mode.support.size(),response,0});
    return true;
}

bool find_pressure_mode(const PressureStencil &a, PressureModes &mode, int peak, int budget,
                        double &remaining_error_budget, double_vec &x, double_vec &product)
{
    const double eps = std::numeric_limits<double>::epsilon();
    const auto index = mode.projections.size();
    if (!index && mode.previous_rows != a.nodes) {
        mode.seeds.clear();
        mode.previous_rows = a.nodes;
    }
    if (mode.seeds.size() <= index) mode.seeds.emplace_back();
    auto &seed = mode.seeds[index];
    for (int n : a.nodes) x[n] = 0;
    for (std::size_t j = 0; j < seed.nodes.size(); ++j) x[seed.nodes[j]] = seed.values[j];
    if (x[peak] != 0) mode.reused_seed = true;
    else {
        for (int n : seed.nodes) x[n] = 0;
        x[peak] = 1;
    }
    for (int i = 0; i < budget; ++i) {
        double norm = 0;
        for (int n : a.nodes) {
            product[n] = symmetric_product<double>(a,mode.root_scale,x,n);
            norm += product[n]*product[n];
        }
        if (!(norm > 0 && std::isfinite(norm))) return false;
        const double inverse = 1/std::sqrt(norm);
        double change = 0;
        for (int n : a.nodes) {
            product[n] *= inverse;
            change = std::max(change,std::fabs(product[n]-x[n]));
        }
        if (change <= eps) {
            for (int n : a.nodes)
                if (std::fabs(product[n]) < eps) product[n] = 0;
            mode.power_iterations += i+1;
            if (!append_pressure_mode(a,mode,product,remaining_error_budget)) return false;
            seed.nodes.clear();
            seed.values.clear();
            for (int n : a.nodes) {
                if (!product[n]) continue;
                seed.nodes.push_back(n);
                seed.values.push_back(product[n]);
            }
            return true;
        }
        x.swap(product);
    }
    return false;
}

// Bound F(K-cc^T) by weighted absolute row sums. Off-stencil entries
// factor, so the bound costs one stencil traversal per scaling.
double remaining_pressure_bound(const PressureStencil &a, const PressureModes &mode,
                                double_vec &scale, double_vec &next)
{
    const auto &c = mode.correction;
    for (int n : a.nodes) scale[n] = mode.root_scale[n];
    double best = std::numeric_limits<double>::infinity();
    for (int pass = 0; pass < 3; ++pass) {
        long double total = 0;
        const auto &last = mode.projections.back();
        for (auto j = last.begin; j < last.end; ++j) {
            const int n = mode.support[j];
            total += static_cast<long double>(std::fabs(c[n]))*scale[n];
        }
        double upper = 0;
        for (std::size_t i = 0; i < a.nodes.size(); ++i) {
            const int n = a.nodes[i];
            double sum = 0;
            long double outside = total;
            for (auto j = a.row[n]; j < a.row[n+1]; ++j) {
                const int m = a.column[j];
                sum += std::fabs(a.weight[j]-c[n]*c[m])*scale[m];
                outside -= static_cast<long double>(std::fabs(c[m]))*scale[m];
            }
            next[n] = a.scale[i]*(sum+std::fabs(c[n])*std::max(0.L,outside));
            if (!std::isfinite(next[n])) return std::numeric_limits<double>::infinity();
            upper = std::max(upper,next[n]/scale[n]);
            if (!next[n]) next[n] = scale[n];
        }
        best = std::min(best,upper);
        scale.swap(next);
    }
    return best;
}

// A short outer product can be merged into the sparse operator once.
// Include all new links, even across disconnected stencil neighborhoods.
// The full conductance used for the flux balance is never overwritten.
bool merge_pressure_mode_into_stencil(const PressureStencil &a, PressureModes &modes, std::size_t link_limit,
                                      double_vec &seen)
{
    const auto &last = modes.projections.back();
    const auto size = last.end-last.begin;
    if (!size || size > link_limit/size || link_limit < a.weight.size()) return false;
    const auto &c = modes.correction;
    // A row of length d can cover at most d columns of the correction.
    // Reject unaffordable fill before copying even one stencil entry.
    std::size_t columns = 0;
    for (auto j = last.begin; j < last.end; ++j) columns += c[modes.support[j]] != 0;
    auto room = link_limit-a.weight.size();
    for (auto j = last.begin; j < last.end; ++j) {
        const int n = modes.support[j];
        const auto length = a.row[n+1]-a.row[n];
        if (c[n] == 0 || columns <= length) continue;
        if (columns-length > room) return false;
        room -= columns-length;
    }
    auto &out = modes.scratch;
    out.row.assign(a.row.size(),0);
    out.column.clear();
    out.weight.clear();
    out.column.reserve(a.weight.size());
    out.weight.reserve(a.weight.size());
    for (auto i = last.begin; i < last.end; ++i) seen[modes.support[i]] = -1;
    int previous = -1;
    for (int n : a.nodes) {
        if (n <= previous) return false; // CSR requires increasing row indices.
        previous = n;
        const auto start = out.weight.size();
        for (auto j = a.row[n]; j < a.row[n+1]; ++j) {
            const int m = a.column[j];
            out.column.push_back(m);
            out.weight.push_back(a.weight[j]-c[n]*c[m]);
            seen[m] = n;
        }
        if (c[n] != 0) {
            for (auto j = last.begin; j < last.end; ++j) {
                const int m = modes.support[j];
                if (seen[m] == n || c[m] == 0) continue;
                out.column.push_back(m);
                out.weight.push_back(-c[n]*c[m]);
            }
        }
        out.row[n+1] = out.weight.size()-start;
    }
    if (out.weight.size() > link_limit) return false;
    for (std::size_t i = 1; i < out.row.size(); ++i) out.row[i] += out.row[i-1];
    std::swap(modes.reduced,out);
    return true;
}

// Compare a shorter series with its setup cost. A dense rank-one
// correction may still pay off as a separate dot product if it cannot
// be stored in the sparse matrix. A zero budget forbids adding entries.
std::size_t pressure_mode_link_budget(const PressureStencil &stencil, int visits, bool device,
                                      int degree, int reduced_degree, int iterations,
                                      std::size_t support_size, std::size_t original_links,
                                      bool &separate_term_saves_work)
{
    separate_term_saves_work = false;
    if (!reduced_degree || reduced_degree >= degree) return 0;
    const double rows = stencil.nodes.size(), links = stencil.weight.size();
    const double setup = (2*iterations+10)*(3*links+4*rows);
    const double support = support_size;
    const double saved = pressure_series_work(degree,visits,rows,links)-
                         pressure_series_work(reduced_degree,visits,rows,links)-setup-6*visits*support;
    if (!(saved > 0)) return 0;

    const double sweeps = double(visits)*reduced_degree;
    const double products = device ? support : 1;
    const double separate_term_work = sweeps*(3*support*products+2*rows);
    separate_term_saves_work = separate_term_work < saved;
    const double extra_links = (std::min(saved,separate_term_work)-(3*links+4*rows))/(3*sweeps);
    if (!(extra_links >= 0)) return 0;
    // Allow at most one extra link per original link across all modes.
    return std::size_t(std::min(2.*original_links,links+extra_links));
}

void reset_pressure_projections(PressureModes &modes, std::size_t nodes)
{
    modes.projections.clear();
    modes.left.clear();
    modes.right.clear();
    modes.support.clear();
    modes.reduced.row.clear();
    modes.power_iterations = 0;
    modes.reused_seed = false;
    modes.has_separate_rank_one_term = false;
    modes.root_scale.resize(nodes);
}

// Keep seeds for the accepted modes. A rejected trial may have appended
// part of a projection before its residual or cost was known.
void discard_unused_pressure_modes(PressureModes &modes)
{
    modes.seeds.resize(modes.projections.size());
    const auto kept = modes.projections.empty() ? 0 : modes.projections.back().end;
    modes.support.resize(kept);
    modes.right.resize(kept);
    modes.left.resize(kept);
}

} // namespace

bool separate_pressure_modes(const PressureStencil &a, int visits, bool device, int &degree, double &bound,
                             PressureModes &modes, double_vec &current, double_vec &older)
{
    reset_pressure_projections(modes,current.size());
    const double eps = std::numeric_limits<double>::epsilon();
    double remaining_error_budget = eps/2;
    const double margin = bound*(a.nodes.size()+1)*eps;
    const auto &matrix = modes.reduced;
    // Reserve half the error for the final polynomial. Each accepted
    // projection is contractive in storage coordinates, so errors add.
    while (degree > 1) {
        const PressureStencil residual{a.nodes,matrix.column,matrix.row,matrix.weight,a.scale};
        const auto &op = matrix.row.empty() ? a : residual;
        int peak = -1;
        const int budget = pressure_mode_search_budget(op,visits,degree,modes.root_scale,peak);
        if (!budget) break;
        const int before = modes.power_iterations;
        const auto accepted = modes.projections.size();
        const auto start = modes.support.size();
        if (!find_pressure_mode(op,modes,peak,budget,remaining_error_budget,current,older)) break;
        const double remaining = remaining_pressure_bound(op,modes,current,older)+(accepted+1)*margin;
        const int reduced = phi2_chebyshev_degree(remaining,.5);
        bool separate_term_saves_work;
        const auto link_budget = pressure_mode_link_budget(op,visits,device,degree,reduced,
            modes.power_iterations-before,modes.support.size()-start,a.weight.size(),separate_term_saves_work);
        if (!link_budget || !merge_pressure_mode_into_stencil(op,modes,link_budget,current)) {
            if (!separate_term_saves_work) {
                modes.projections.resize(accepted);
                break;
            }
            modes.has_separate_rank_one_term = true;
        }
        bound = remaining;
        degree = reduced;
        if (modes.has_separate_rank_one_term) break;
    }
    discard_unused_pressure_modes(modes);
    return !modes.projections.empty();
}
