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
int phi2_chebyshev_degree(double bound)
{
    const double eps = std::numeric_limits<double>::epsilon();
    if (!(bound > 0 && bound*std::sqrt(eps) <= 1)) return 0;
    const double log_inverse_epsilon = -std::log(eps);
    const double ellipse_log_radius = std::acosh(1+2*log_inverse_epsilon/bound);
    if (!std::isfinite(ellipse_log_radius)) return 0;
    const double log_bound = 2*log_inverse_epsilon+std::log(4/(log_inverse_epsilon*log_inverse_epsilon));
    return std::max(1,int(std::ceil(log_bound/ellipse_log_radius))-1);
}

// Price both evaluations of phi_2 on the same principal submatrix.
// Each doubling uses three triangular products except the last two.
// Sparse cost includes the DCT, loads of the coefficient, column and
// vector entry, and four row operations per polynomial recurrence.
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
        const double n = width[i], folds = std::ceil(std::log2(2*bound));
        dense += .5*n*n*(n+1)*(folds == 1 ? 1 : 3*(folds-1));
    }
    const int degree = phi2_chebyshev_degree(norm);
    if (!degree || degree*(degree+double(stages)*active) > saved) return false;
    return degree*(degree+stages*(3*links+4.*active)) < dense;
}

void phi2_chebyshev_coefficients(double bound, int degree, double_vec &coef)
{
    // DCT-I at the extrema. Reuse the cosine samples at all orders.
    double_vec cosine(2*degree), value(degree+1);
    for (int j = 0; j < degree; ++j) cosine[j] = std::cos(M_PI*j/degree);
    cosine[degree] = -1;
    for (int j = 1; j < degree; ++j) cosine[2*degree-j] = cosine[j];
    for (int j = 0; j <= degree; ++j) {
        const double x = .5*bound*(1-cosine[j]);
        if (x >= .5) value[j] = (x+std::expm1(-x))/(x*x);
        else {
            double term = .5, sum = term;
            for (int k = 3; ; ++k) {
                term *= -x/k;
                if (sum+term == sum) break;
                sum += term;
            }
            value[j] = sum;
        }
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
