#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <numeric>

#include "constants.hpp"
#include "utils.hpp"
#include "matprops.hpp"
#include "hydraulics.hpp"
#include "compaction_flow.hpp"


namespace {

    // Gas constant (J mol^-1 K^-1) of the Chen & Morgan creep law and of pore healing.
    constexpr double gas_constant = 8.3144;

    #pragma acc routine seq
    inline double rsf_slip_rate_eff(double slip_rate)
    {
        const double cutoff = 1e-16;
        return (slip_rate > cutoff) ? slip_rate : cutoff;
    }

    #pragma acc routine seq
    double get_prem_pressure(double depth)
    {
        // reference pressure profile from isotropic PREM model
        const int nlayers = 46;
        const double
            ref_depth[] = { 0e3,    3e3,    15e3,   24.4e3, 40e3,
                            60e3,   80e3,   115e3,  150e3,  185e3,
                            220e3,  265e3,  310e3,  355e3,  400e3,
                            450e3,  500e3,  550e3,  600e3,  635e3,
                            670e3,  721e3,  771e3,  871e3,  971e3,
                            1071e3, 1171e3, 1271e3, 1371e3, 1471e3,
                            1571e3, 1671e3, 1771e3, 1871e3, 1971e3,
                            2071e3, 2171e3, 2271e3, 2371e3, 2471e3,
                            2571e3, 2671e3, 2741e3, 2771e3, 2871e3,
                            prem_max_depth };

        // pressure in PREM table is given in kilobar, converted to 10^8 Pa
        const double
            ref_pressure[] = { 0e8,      0.3e8,    3.3e8,    6.0e8,    11.2e8,
                               17.8e8,   24.5e8,   36.1e8,   47.8e8,   59.4e8,
                               71.1e8,   86.4e8,   102.0e8,  117.7e8,  133.5e8,
                               152.2e8,  171.3e8,  190.7e8,  210.4e8,  224.3e8,
                               238.3e8,  260.7e8,  282.9e8,  327.6e8,  372.8e8,
                               418.6e8,  464.8e8,  511.6e8,  558.9e8,  606.8e8,
                               655.2e8,  704.1e8,  753.5e8,  803.6e8,  854.3e8,
                               905.6e8,  957.6e8,  1010.3e8, 1063.8e8, 1118.2e8,
                               1173.4e8, 1229.7e8, 1269.7e8, 1287.0e8, 1345.6e8,
                               1357.5e8 };

        // PREM model doesn't work if depth is above sea level, always returns 0 pressure
        if (depth <= 0) return 0;

        // Deeper than prem_max_depth no row matches: the last segment is extrapolated. mesh.zlength
        // is checked against the limit at input and the mesh itself before the initial stress
        // (check_prem_depth in ic.cxx), so only nodes that move deeper, as in a diverged run, get
        // there. A NaN depth gives a NaN pressure, which the run's NaN checks catch.
        int n;
        for (n=1; n<nlayers-1; n++) {
            if (depth <= ref_depth[n]) break;
        }

        // linear interpolation
        double pressure = ref_pressure[n-1] + (ref_pressure[n] - ref_pressure[n-1]) *
            (depth - ref_depth[n-1]) / (ref_depth[n] - ref_depth[n-1]);

        return pressure;
    }


    #pragma acc routine seq
    double get_prem_pressure_modified(double depth)
    {
        // reference pressure profile from isotropic PREM model, modified for
        // average continental crust (density 2800 kg/m^3, thickness 24.4 km)
        const int nlayers = 46;
        const double
            ref_depth[] = { 0e3,    3e3,    15e3,   24.4e3, 40e3,
                            60e3,   80e3,   115e3,  150e3,  185e3,
                            220e3,  265e3,  310e3,  355e3,  400e3,
                            450e3,  500e3,  550e3,  600e3,  635e3,
                            670e3,  721e3,  771e3,  871e3,  971e3,
                            1071e3, 1171e3, 1271e3, 1371e3, 1471e3,
                            1571e3, 1671e3, 1771e3, 1871e3, 1971e3,
                            2071e3, 2171e3, 2271e3, 2371e3, 2471e3,
                            2571e3, 2671e3, 2741e3, 2771e3, 2871e3,
                            prem_max_depth };

        // pressure in PREM table is given in kilobar, converted to 10^8 Pa
        const double
            ref_pressure[] = { 0e8,      0.82e8,    4.1e8,    6.7e8,    11.2e8,
                               17.8e8,   24.5e8,   36.1e8,   47.8e8,   59.4e8,
                               71.1e8,   86.4e8,   102.0e8,  117.7e8,  133.5e8,
                               152.2e8,  171.3e8,  190.7e8,  210.4e8,  224.3e8,
                               238.3e8,  260.7e8,  282.9e8,  327.6e8,  372.8e8,
                               418.6e8,  464.8e8,  511.6e8,  558.9e8,  606.8e8,
                               655.2e8,  704.1e8,  753.5e8,  803.6e8,  854.3e8,
                               905.6e8,  957.6e8,  1010.3e8, 1063.8e8, 1118.2e8,
                               1173.4e8, 1229.7e8, 1269.7e8, 1287.0e8, 1345.6e8,
                               1357.5e8 };

        // PREM model doesn't work if depth is above sea level, always returns 0 pressure
        if (depth <= 0) return 0;

        // Deeper than prem_max_depth no row matches: the last segment is extrapolated. mesh.zlength
        // is checked against the limit at input and the mesh itself before the initial stress
        // (check_prem_depth in ic.cxx), so only nodes that move deeper, as in a diverged run, get
        // there. A NaN depth gives a NaN pressure, which the run's NaN checks catch.
        int n;
        for (n=1; n<nlayers-1; n++) {
            if (depth <= ref_depth[n]) break;
        }

        // linear interpolation
        double pressure = ref_pressure[n-1] + (ref_pressure[n] - ref_pressure[n-1]) *
            (depth - ref_depth[n-1]) / (ref_depth[n] - ref_depth[n-1]);

        return pressure;
    }

    #pragma acc routine seq
    static inline double param_at(const double_vec &v, int m)
    {
        const std::size_t n = v.size();
        if (n == 0) return 0.0;
        if (n == 1) return v[0];
        std::size_t idx = static_cast<std::size_t>(m);
        if (idx >= n) idx = n - 1;
        return v[idx];
    }


    #pragma acc routine seq
    template<class Weight>
    double arithmetic_mean(const double_vec &s, const std::vector<Weight> &n,
                           const double_vec *porosity = nullptr)
    {
        if (s.size() == 1) return s[0];

        double result = 0;
        Weight m = 0;
        #pragma acc loop seq
        for (std::size_t i=0; i<s.size(); i++) {
            // Absent materials add 0*s[i] == 0 and 0 to m, so skipping is exact.
            if (n[i] == 0 || (porosity && (*porosity)[i] == 0)) continue;
            result += n[i] * s[i];
            m += n[i];
        }
        return porosity && m == 0 ? s[0] : result / m;
    }


    #pragma acc routine seq
    template<class Weight>
    double harmonic_mean(const double_vec &s, const std::vector<Weight> &n,
                         const double_vec *porosity = nullptr)
    {
        if (s.size() == 1) return s[0];

        double result = 0;
        Weight m = 0;
        #pragma acc loop seq
        for (std::size_t i=0; i<s.size(); i++) {
            // Absent materials add 0/s[i] == 0 and 0 to m, so skipping is exact --
            // and it avoids the 0/0 = NaN an absent material with s[i] == 0 gave.
            if (n[i] == 0 || (porosity && (*porosity)[i] == 0)) continue;
            result += n[i] / s[i];
            m += n[i];
        }
        return porosity && m == 0 ? s[0] : m / result;
    }
}


double initial_porosity(const IC &ic, const int_vec &marker_counts)
{
    return arithmetic_mean(ic.porosity, marker_counts);
}

double initial_porosity(const IC &ic, const double_vec &fractions)
{
    return arithmetic_mean(ic.porosity, fractions);
}


void initialize_porosity(const Param &param, Variables &var)
{
    #pragma acc wait
    var.porosity->resize(var.nelem);
    for (int e = 0; e < var.nelem; ++e)
        (*var.porosity)[e] = initial_porosity(param.ic, (*var.elemmarkers)[e]);
}


double loading_water_pressure(const Param& param, double z_surf)
{
    if (!param.bc.has_water_loading)
        return 0.0;
    return param.bc.sea_water_density * param.control.gravity
           * std::max(param.control.surf_base_level - z_surf, 0.0);
}


double ref_pressure(const Param& param, double z)
{
    // Get pressure at this depth
    double depth = -z;
    double p = 0;

    if (param.control.ref_pressure_option == 0) {
        if (param.control.has_hydraulic_diffusion) {
        // Modified density considering porosity for hydraulic diffusion
            const int ref = param.mat.mattype_ref;
            const double phi = param.ic.porosity[ref];
            p = (param.mat.rho0[ref]*(1 - phi) + param.mat.fluid_rho0[ref]*phi)
                * param.control.gravity * depth;
        } else {
            // Standard reference pressure without hydraulic diffusion
            p = param.mat.rho0[param.mat.mattype_ref] * param.control.gravity * depth;
        }
    }
    else if (param.control.ref_pressure_option == 1)
        p = get_prem_pressure(depth);
    else if (param.control.ref_pressure_option == 2)
        p = get_prem_pressure_modified(depth);
    else if (param.control.ref_pressure_option == 3) {
        // Depth-integrated lithostatic pressure using a linear temperature profile.
        // Accounts for T-dependent density: rho(T) = rho0*(1 - alpha*(T - celsius0))
        // T(depth) = T_top + (T_bot - T_top)*depth/zlength  [linear geotherm]
        // p(depth) = rho0*g * integral_0^depth [1 - alpha*(T(z) - celsius0)] dz
        //          = rho0*g*depth * [1 - alpha*(T_top - celsius0)
        //                              - alpha*(T_bot - T_top)*depth/(2*zlength)]
        if (depth <= 0) {
            p = 0;
        } else {
            const double celsius0 = 273.0;
            double alpha_ref = param.mat.alpha[param.mat.mattype_ref];
            double rho0_ref  = param.mat.rho0[param.mat.mattype_ref];
            double T_top     = param.bc.surface_temperature;
            double T_bot     = param.bc.mantle_temperature;
            p = rho0_ref * param.control.gravity * depth
                * (1.0 - alpha_ref * (T_top - celsius0)
                       - alpha_ref * (T_bot - T_top) * depth / (2.0 * param.mesh.zlength));
        }
    }
    else if (param.control.ref_pressure_option == 4) {
        // Two-layer RTI benchmark: correct layered hydrostatic pressure.
        // Upper half (depth <= zlength/2): density rho0[0].
        // Lower half (depth >  zlength/2): density rho0[1].
        // Each layer is in exact force balance with this profile, so only
        // the sinusoidal interface perturbation drives flow.
        double d1 = param.mesh.zlength * 0.5;
        double rho1 = param.mat.rho0[0];
        double rho2 = (param.mat.nmat >= 2) ? param.mat.rho0[1] : rho1;
        if (depth <= d1)
            p = rho1 * param.control.gravity * depth;
        else
            p = rho1 * param.control.gravity * d1
              + rho2 * param.control.gravity * (depth - d1);
    }
    return p;
}


// Only an NPROF build creates the lookup tables, and only there do the *_safe functions read them;
// elsewhere they are null, and binding a reference to null is undefined even if it is never read.
static const double_vec& table_or_empty(const double_vec *table)
{
    static const double_vec empty;
    return table ? *table : empty;
}


DiffusionShape::DiffusionShape()
{
    for (int i = 0; i < NDIMS; ++i) matrix[i][i] = 1;
}

// Components are [xx, yy, zz, xy, xz, yz]; 2D keeps the x-z plane.
DiffusionShape::DiffusionShape(const double_vec &components) : DiffusionShape()
{
    if (components.empty()) return;
    const int slot[FULL_NDIMS][FULL_NDIMS] = {{0,3,4}, {3,1,5}, {4,5,2}};
    for (int i = 0; i < NDIMS; ++i) {
        const int a = (i == NDIMS - 1) ? FULL_NDIMS - 1 : i;
        for (int j = 0; j < NDIMS; ++j) {
            const int b = (j == NDIMS - 1) ? FULL_NDIMS - 1 : j;
            matrix[i][j] = components[slot[a][b]];
        }
    }
    update_bound();
}

void DiffusionShape::update_bound()
{
    bound = 0;
    anisotropic = false;
    for (int i = 0; i < NDIMS; ++i) {
        double row = 0;
        for (int j = 0; j < NDIMS; ++j) {
            const double value = matrix[i][j];
            row += std::abs(value);
            anisotropic |= value != double(i == j);
        }
        bound = std::max(bound, row);
    }
}

bool shapes_differ(const std::vector<double_vec>& shapes)
{
    if (shapes.empty()) return false;
    const DiffusionShape first(shapes.front());
    return std::any_of(shapes.begin() + 1, shapes.end(), [&](const double_vec& components) {
        const DiffusionShape other(components);
        for (int i = 0; i < NDIMS; ++i)
            if (!std::equal(first.matrix[i], first.matrix[i] + NDIMS, other.matrix[i])) return true;
        return false;
    });
}

bool DiffusionShape::is_positive_definite() const
{
    if (!anisotropic) return true;
    if (!(bound > 0 && std::isfinite(bound))) return false;
    double lower[NDIMS][NDIMS] = {};
    for (int i = 0; i < NDIMS; ++i)
        for (int j = 0; j <= i; ++j) {
            double pivot = matrix[i][j] / bound;
            for (int k = 0; k < j; ++k) pivot -= lower[i][k] * lower[j][k];
            if (i == j) {
                if (!(pivot > 0)) return false;
                lower[i][j] = std::sqrt(pivot);
            } else {
                lower[i][j] = pivot / lower[j][j];
            }
        }
    return true;
}

namespace {
template<std::size_t N> using Vector = std::array<double, N>;
template<std::size_t N> using Matrix = std::array<Vector<N>, N>;
using KelvinMatrix = Matrix<KELVIN_DIM>;

template<std::size_t N>
Matrix<N> cholesky(const Matrix<N>& a)
{
    Matrix<N> lower{};
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
            double pivot = a[i][j];
            for (std::size_t k = 0; k < j; ++k) pivot -= lower[i][k] * lower[j][k];
            if (i == j && !(pivot > 0 && std::isfinite(pivot)))
                die(EXIT_CONFIG_VALUE, "A material tensor is not numerically positive definite.");
            lower[i][j] = i == j ? std::sqrt(pivot) : pivot / lower[j][j];
        }
    return lower;
}

template<std::size_t N>
Vector<N> solve_cholesky(const Matrix<N>& lower, Vector<N> rhs)
{
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < i; ++j) rhs[i] -= lower[i][j] * rhs[j];
        rhs[i] /= lower[i][i];
    }
    for (std::size_t i = N; i-- > 0;) {
        for (std::size_t j = i + 1; j < N; ++j) rhs[i] -= lower[j][i] * rhs[j];
        rhs[i] /= lower[i][i];
    }
    return rhs;
}

template<std::size_t N>
Matrix<N> inverse_spd(const Matrix<N>& matrix)
{
    const auto lower = cholesky(matrix);
    Matrix<N> inverse{};
    for (std::size_t j = 0; j < N; ++j) {
        Vector<N> unit{};
        unit[j] = 1;
        const auto column = solve_cholesky(lower, unit);
        for (std::size_t i = j; i < N; ++i) inverse[i][j] = inverse[j][i] = column[i];
    }
    return inverse;
}

template<std::size_t N>
void add_scaled(Matrix<N>& target, double factor, const Matrix<N>& source)
{
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j) target[i][j] += factor * source[i][j];
}

template<std::size_t N>
double matrix_bound(const Matrix<N>& a)
{
    double bound = 0;
    for (const auto& row : a) {
        double sum = 0;
        for (double value : row) sum += std::abs(value);
        bound = std::max(bound, sum);
    }
    return bound;
}

Matrix<NDIMS> diffusion_matrix(const DiffusionShape& shape)
{
    Matrix<NDIMS> matrix;
    for (int i = 0; i < NDIMS; ++i)
        std::copy_n(shape.matrix[i], NDIMS, matrix[i].begin());
    return matrix;
}

DiffusionShape diffusion_shape(const Matrix<NDIMS>& matrix)
{
    DiffusionShape shape;
    for (int i = 0; i < NDIMS; ++i)
        std::copy(matrix[i].begin(), matrix[i].end(), shape.matrix[i]);
    shape.update_bound();
    return shape;
}

// The shape shared by all materials, or the identity if they differ.
DiffusionShape shared_shape(const std::vector<double_vec>& shapes)
{
    if (shapes.empty() || shapes_differ(shapes)) return DiffusionShape();
    return DiffusionShape(shapes.front());
}

TIStiffness isotropic_stiffness(double bulk, double shear)
{
    const double lambda = bulk - 2.0 / 3.0 * shear;
    return {lambda + 2 * shear, lambda + 2 * shear, shear, shear, lambda};
}

constexpr double sqrt2 = 1.4142135623730950488;
constexpr KelvinVector identity = {1, 1, 1, 0, 0, 0};

// TI stiffness and Maxwell mode fluidities on the Kelvin basis for the unit
// axis n, as sums of the projectors onto the modes of a TI tensor (Mehrabadi
// and Cowin, 1990): n n and I - n n for the normal block, shear containing the
// axis, shear in the plane, and isochoric extension along the axis.
// mode_fluidity[i] is the fluidity of mode i at unit viscosity and ratio; the
// modes change no volume.
void ti_operators(const double* axis, const TIStiffness& c, KelvinMatrix& stiffness,
                  std::array<KelvinMatrix, FULL_NDIMS>& mode_fluidity)
{
    // Kelvin slot k holds tensor component (first[k], second[k]).
    constexpr int first[KELVIN_DIM] = {0, 1, 2, 0, 0, 1};
    constexpr int second[KELVIN_DIM] = {0, 1, 2, 1, 2, 2};
    KelvinVector axial, plane, axial_dev;
    for (int i = 0; i < KELVIN_DIM; ++i) {
        axial[i] = axis[first[i]] * axis[second[i]] * (i < FULL_NDIMS ? 1 : sqrt2);
        plane[i] = identity[i] - axial[i];
        axial_dev[i] = axial[i] - 0.5 * plane[i];
    }
    for (int j = 0; j < KELVIN_DIM; ++j) {
        double u[FULL_NDIMS]{};
        u[first[j]] = axis[second[j]] / (j < FULL_NDIMS ? 1 : sqrt2);
        u[second[j]] = axis[first[j]] / (j < FULL_NDIMS ? 1 : sqrt2);
        for (int d = 0; d < FULL_NDIMS; ++d) u[d] -= axial[j] * axis[d];
        for (int i = j; i < KELVIN_DIM; ++i) {
            const int a = first[i], b = second[i];
            const double cross = (axis[a] * u[b] + u[a] * axis[b]) * (i < FULL_NDIMS ? 1 : sqrt2);
            const double tangent = double(i == j) - cross - axial[i]*axial[j] - 0.5*plane[i]*plane[j];
            const double extension = axial_dev[i] * axial_dev[j] * (2.0/3.0);
            stiffness[i][j] = stiffness[j][i] =
                (c.a - c.n) * plane[i]*plane[j] + c.c * axial[i]*axial[j] +
                c.f * (plane[i]*axial[j] + axial[i]*plane[j]) + 2*c.l*cross + 2*c.n*tangent;
            const double mode[FULL_NDIMS] = {cross, tangent, extension};
            for (int k = 0; k < FULL_NDIMS; ++k)
                mode_fluidity[k][i][j] = mode_fluidity[k][j][i] = 0.5 * mode[k];
        }
    }
}

// Kelvin rotation into an orthonormal frame whose local z is the unit axis n.
// A TI tensor about n does not depend on the in-plane directions.
KelvinMatrix axis_frame(const double n[FULL_NDIMS])
{
    const bool use_x = std::abs(n[0]) < 0.9;
    const double along = use_x ? n[0] : n[1];
    double u[FULL_NDIMS] = {use_x ? 1.0 : 0.0, use_x ? 0.0 : 1.0, 0};
    for (int d = 0; d < FULL_NDIMS; ++d) u[d] -= along * n[d];
    const double norm = std::hypot(u[0], u[1], u[2]);
    for (double& x : u) x /= norm;
    const double v[FULL_NDIMS] = {n[1]*u[2] - n[2]*u[1], n[2]*u[0] - n[0]*u[2], n[0]*u[1] - n[1]*u[0]};
    const double* row[FULL_NDIMS] = {u, v, n};
    constexpr int first[KELVIN_DIM] = {0, 1, 2, 0, 0, 1};
    constexpr int second[KELVIN_DIM] = {0, 1, 2, 1, 2, 2};
    // Column j holds the local Kelvin components of basis tensor j.
    KelvinMatrix rotation{};
    for (int i = 0; i < KELVIN_DIM; ++i)
        for (int j = 0; j < KELVIN_DIM; ++j) {
            const int a = first[i], b = second[i], c = first[j], d = second[j];
            const double local = j < FULL_NDIMS ? row[a][c] * row[b][c]
                : (row[a][c] * row[b][d] + row[a][d] * row[b][c]) / sqrt2;
            rotation[i][j] = i < FULL_NDIMS ? local : sqrt2 * local;
        }
    return rotation;
}

KelvinVector rotate_kelvin(const KelvinMatrix& rotation, const KelvinVector& v, bool inverse)
{
    KelvinVector out{};
    for (int i = 0; i < KELVIN_DIM; ++i)
        for (int j = 0; j < KELVIN_DIM; ++j) out[i] += (inverse ? rotation[j][i] : rotation[i][j]) * v[j];
    return out;
}

void add_scaled(TIStiffness& target, double factor, const TIStiffness& source)
{
    target.a += factor * source.a;
    target.c += factor * source.c;
    target.l += factor * source.l;
    target.n += factor * source.n;
    target.f += factor * source.f;
}

// Running minimum of positive values. Terms reference / value of the values
// added so far stay at most one, so no reciprocal overflows; update() returns
// the factor that rescales such terms when the minimum drops.
struct RunningMinimum {
    double reference = std::numeric_limits<double>::infinity();
    double update(double value)
    {
        if (value >= reference) return 1;
        const double rescale = value / reference;
        reference = value;
        return rescale;
    }
    double relative(double value) const { return value == reference ? 1 : reference / value; }
};

// Stress increment of a TI law about local z on the local Kelvin basis. The
// two shears creep alone (viscosities mode_eta[0] with L and mode_eta[1] with
// N); the in-plane mean and the axial stress couple through F, and only their
// isochoric extension creeps (mode_eta[2]). The dashpot acts at the midpoint
// stress, and a null mode_eta gives the elastic increment.
KelvinVector local_ti_increment(const TIStiffness& c, const KelvinVector& strain, const KelvinVector& old,
                                double dt, const double* mode_eta, double pressure_shift)
{
    const double half_sum = 0.5 * (strain[0] + strain[1]);
    double dmean = 2 * (c.a - c.n) * half_sum + c.f * strain[2] + pressure_shift;
    double daxial = 2 * c.f * half_sum + c.c * strain[2] + pressure_shift;
    double axis_shear = 0, plane_shear = 0;
    if (mode_eta) {
        axis_shear = 0.5 * dt / mode_eta[0] * c.l;
        plane_shear = 0.5 * dt / mode_eta[1] * c.n;
        const double extension = dt / 6 / mode_eta[2];
        const double normal_mean = c.f - (c.a - c.n), normal_axial = c.c - c.f;
        const double creep = extension * (2 * (old[2] - 0.5 * (old[0] + old[1])) + daxial - dmean) /
            (1 + extension * (normal_axial - normal_mean));
        dmean -= normal_mean * creep;
        daxial -= normal_axial * creep;
    }
    const double difference = (c.n * (strain[0] - strain[1]) - plane_shear * (old[0] - old[1])) / (1 + plane_shear);
    return {dmean + difference, dmean - difference, daxial,
            (2 * c.n * strain[3] - 2 * plane_shear * old[3]) / (1 + plane_shear),
            (2 * c.l * strain[4] - 2 * axis_shear * old[4]) / (1 + axis_shear),
            (2 * c.l * strain[5] - 2 * axis_shear * old[5]) / (1 + axis_shear)};
}

// Take normal differences before centering so spherical stress does no work.
KelvinVector deviatoric_midpoint(const KelvinVector& old, const KelvinVector& increment)
{
    const double x = (old[0] - old[1]) + 0.5 * (increment[0] - increment[1]);
    const double z = (old[2] - old[1]) + 0.5 * (increment[2] - increment[1]);
    const double mean = x / 3 + z / 3;
    return {x - mean, -mean, z - mean,
            old[3] + 0.5 * increment[3], old[4] + 0.5 * increment[4],
            old[5] + 0.5 * increment[5]};
}
} // namespace

// Host data of material anisotropy. The per-material operators are in model
// coordinates; refresh_anisotropy() mixes them into each element by material
// fractions. Materials whose axes are equal or opposite form one axis group.
// An element whose materials all belong to one group is TI about its axis: it
// keeps its mean Love coefficients and takes the closed-form update in the axis
// frame. An element that mixes groups keeps its Kelvin operator and solves the
// 6 x 6 system.
struct MaterialAnisotropy {
    bool rheology = false;  // TI stiffness or TI viscosity
    // Per material: its axis group (the first material of the group), the
    // Kelvin rotation into its axis frame, its viscosity ratios and the
    // fluidity of each mode at unit viscosity and ratio.
    std::vector<int> axis_group;
    std::vector<KelvinMatrix> to_axis;
    std::vector<std::array<double, FULL_NDIMS>> mode_ratios;
    std::vector<std::array<KelvinMatrix, FULL_NDIMS>> mode_fluidity;
    std::vector<TIStiffness> love;                        // per material, with TI stiffness
    std::vector<KelvinMatrix> stiffness;                  // per material, with TI stiffness
    std::vector<DiffusionShape> resistance, conduction;   // per material: inverse permeability, conductivity
    // Per element: the axis group, or -1 - k for the element whose operator is
    // mixed_operator[k] (stiffness, or compliance for Maxwell).
    std::vector<int> element_form;
    std::vector<TIStiffness> element_love;
    std::vector<KelvinMatrix> mixed_operator;
    double_vec stiffness_bound, min_ratio;  // per element; min_ratio over its materials and modes
    std::vector<DiffusionShape> permeability, conductivity;  // per element
};

void MatProps::refresh_anisotropy(int nelem)
{
    MaterialAnisotropy& a = *anisotropy;
    if (a.rheology) {
        a.element_form.resize(nelem);
        a.element_love.resize(nelem);
        a.stiffness_bound.resize(nelem);
        a.min_ratio.resize(nelem);
    }
    if (!a.resistance.empty()) a.permeability.assign(nelem, DiffusionShape());
    if (!a.conduction.empty()) a.conductivity.assign(nelem, DiffusionShape());

#ifndef ACC
    #pragma omp parallel for default(none) shared(a) firstprivate(nelem)
#endif
    for (int e = 0; e < nelem; ++e) {
        const double total = material_weight_sum(e);
        TIStiffness love{};
        double min_ratio = std::numeric_limits<double>::infinity();
        int group = -2;  // no material yet
        Matrix<NDIMS> resistance{}, conduction{};
        // The normalized shape is independent of the porosity multiplier.
        const double k_hyd = a.permeability.empty() ? 0 : harmonic_property(hydraulic_perm,e);
        const double k_th = a.conductivity.empty() ? 0 : k(e);
        for (int m = 0; m < nmat; ++m) {
            const double w = total ? material_weight(e, m) / total : double(m == 0);
            if (w == 0) continue;
            // Voigt mean of the stiffness, harmonic mean of the permeability
            // and arithmetic mean of the conductivity, as for the scalars.
            if (a.rheology) {
                group = (group == -2 || group == a.axis_group[m]) ? a.axis_group[m] : -1;
                for (double ratio : a.mode_ratios[m]) min_ratio = std::min(min_ratio, ratio);
                if (!a.love.empty()) add_scaled(love, w, a.love[m]);
            }
            if (k_hyd > 0)
                add_scaled(resistance, w * (k_hyd / param_at(hydraulic_perm, m)),
                           diffusion_matrix(a.resistance[m]));
            if (k_th > 0)
                add_scaled(conduction, w * (param_at(therm_cond, m) / k_th),
                           diffusion_matrix(a.conduction[m]));
        }
        if (k_hyd > 0) a.permeability[e] = diffusion_shape(inverse_spd(resistance));
        if (k_th > 0) a.conductivity[e] = diffusion_shape(conduction);
        if (!a.rheology) continue;
        a.element_form[e] = group;
        a.min_ratio[e] = min_ratio;
        a.element_love[e] = a.love.empty() ? isotropic_stiffness(bulkm(e), shearm(e)) : love;
    }
    if (!a.rheology) return;

    int mixed = 0;
    for (int& form : a.element_form)
        if (form < 0) form = -1 - mixed++;
    a.mixed_operator.resize(mixed);
#ifndef ACC
    #pragma omp parallel for default(none) shared(a) firstprivate(nelem)
#endif
    for (int e = 0; e < nelem; ++e) {
        KelvinMatrix stiffness{};
        if (a.stiffness.empty()) {
            std::array<KelvinMatrix, FULL_NDIMS> unused;
            const double vertical[] = {0, 0, 1};
            ti_operators(vertical, a.element_love[e], stiffness, unused);
        } else {
            const double total = material_weight_sum(e);
            for (int m = 0; m < nmat; ++m) {
                const double w = total ? material_weight(e, m) / total : double(m == 0);
                if (w > 0) add_scaled(stiffness, w, a.stiffness[m]);
            }
        }
        a.stiffness_bound[e] = matrix_bound(stiffness);
        const int form = a.element_form[e];
        if (form < 0)
            a.mixed_operator[-1 - form] = rheol_type == rh_maxwell ? inverse_spd(stiffness) : stiffness;
    }
}

MatProps::MatProps(const Param& p, const Variables& var) :
  rheol_type(p.mat.rheol_type),
  nmat(p.mat.nmat),
  permeability_shape(shared_shape(p.mat.permeability_shapes)),
  conductivity_shape(shared_shape(p.mat.conductivity_shapes)),
  has_conductivity_shape(conductivity_shape.anisotropic || shapes_differ(p.mat.conductivity_shapes)),
  permeability_evolution_option(p.mat.permeability_evolution_option),
  has_partial_saturation(std::any_of(p.mat.pore_saturation_option.begin(), p.mat.pore_saturation_option.end(),
                            [](int m) { return m != saturation_full; })),
  use_saturated_heat_capacity(p.control.has_hydraulic_diffusion && !has_partial_saturation),
  saturation_weighted_storage(has_partial_saturation && p.mat.pore_saturation_storage_option == 1),
  finite_density(p.control.fluid_mass_option == 1),
  plastic_transport(p.control.porosity_evolution_option == porosity_evolution_plastic),
  is_plane_strain(p.mat.is_plane_strain),
  visc_min(p.mat.visc_min),
  visc_max(p.mat.visc_max),
  visc_cut(p.mat.visc_cut),
  tension_max(p.mat.tension_max),
  therm_diff_max(p.mat.therm_diff_max),
  coord(*var.coord),
  connectivity(*var.connectivity),
  temperature(*var.temperature),
  stress(*var.stress),
  stressyy(p.mat.is_plane_strain ? var.stressyy : nullptr),
  strain_rate(*var.strain_rate),
  elemmarkers(*var.elemmarkers),
  material_fractions(var.material_fractions),
  log_table(table_or_empty(var.log_table)),
  tan_table(table_or_empty(var.tan_table)),
  sin_table(table_or_empty(var.sin_table)),
  porosity(var.porosity),
  pore_strain(var.pore_strain), plastic_porosity(var.plastic_porosity), created_pores(var.created_pores)
{
    rho0 = p.mat.rho0;
    expansivity = p.mat.alpha;
    bulk_modulus = p.mat.bulk_modulus;
    shear_modulus = p.mat.shear_modulus;
    visc_exponent = p.mat.visc_exponent;
    visc_coefficient = p.mat.visc_coefficient;
    visc_activation_energy = p.mat.visc_activation_energy;
    visc_activation_volume = p.mat.visc_activation_volume;
    visc_fixed         = p.mat.visc_fixed;
    heat_capacity = p.mat.heat_capacity;
    fluid_heat_capacity = p.mat.fluid_heat_capacity;
    therm_cond = p.mat.therm_cond;
    pls0 = p.mat.pls0;
    pls1 = p.mat.pls1;
    cohesion0 = p.mat.cohesion0;
    cohesion1 = p.mat.cohesion1;
    friction_angle0 = p.mat.friction_angle0;
    friction_angle1 = p.mat.friction_angle1;
    dilation_angle0 = p.mat.dilation_angle0;
    dilation_angle1 = p.mat.dilation_angle1;
    critical_state_porosity = p.mat.critical_state_porosity;
    // The integral of a weakening positive angle already sets the pore
    // capacity. Using accumulated shear again would preclude reopening.
    if (!critical_state_porosity.empty())
        for (int m = 0; m < nmat; ++m)
            if (dilation_angle0[m] > dilation_angle1[m] && dilation_angle1[m] >= 0)
                dilation_angle1[m] = dilation_angle0[m];
    duvaut_lions_time = p.mat.duvaut_lions_time;
    cohesion_slope.assign(nmat, 0);
    friction_slope.assign(nmat, 0);
    dilation_slope.assign(nmat, 0);
    // param_at: a model without plasticity may leave these vectors empty.
    for (int m = 0; m < nmat; ++m) {
        const double span = param_at(pls1, m) - param_at(pls0, m);
        if (!(span > 0)) continue;   // no weakening segment
        cohesion_slope[m] = (param_at(cohesion1, m) - param_at(cohesion0, m)) / span;
        friction_slope[m] = (param_at(friction_angle1, m) - param_at(friction_angle0, m)) / span;
        dilation_slope[m] = (param_at(dilation_angle1, m) - param_at(dilation_angle0, m)) / span;
    }

    // Hydraulic parameters
    porosity0 = p.ic.porosity;
    frames = p.mat.frames;
    if (!frames.empty()) prepare_storage();
    has_nonporous_material = p.control.has_hydraulic_diffusion &&
        std::find(porosity0.begin(), porosity0.end(), 0.0) != porosity0.end();
    dual_porosity_storage = p.mat.dual_porosity_storage;
    dual_porosity_exchange = p.mat.dual_porosity_exchange;
    hydraulic_perm = p.mat.hydraulic_perm;
    permeability_exponent = p.mat.permeability_exponent;
    if (p.mat.permeability_reference_porosity != porosity0)
        permeability_reference_porosity = p.mat.permeability_reference_porosity;
    pore_recovery_time = p.mat.pore_recovery_time;
    pore_recovery_temperature = p.mat.pore_recovery_temperature;
    pore_recovery_energy = p.mat.pore_recovery_energy;
    fluid_rho0 = p.mat.fluid_rho0;
    fluid_alpha = p.mat.fluid_alpha;
    fluid_bulk_modulus = p.mat.fluid_bulk_modulus;
    fluid_visc = p.mat.fluid_visc;
    biot_coeff = p.mat.biot_coeff;
    frame_yield_by_mat = p.mat.frame_yield;
    compaction_flow = p.control.is_compaction_flow();
    melt_porosity = p.porosity_is_melt();
    has_hydraulic_diffusion = p.control.has_hydraulic_diffusion;
    porosity_weakening = p.mat.porosity_weakening;
    compaction_weakened_viscosity_floor = p.control.compaction_weakened_viscosity_floor;
    melt_rho = cf_rho_f(p);
    // Melt-borne transport is unconditional under compaction flow, INCLUDING with
    // has_thermal_diffusion off: the advection term is assembled there too, so the mixture
    // rho*cp it divides by must be the mixture as well. Gated on conduction, the advection-only
    // mode would transport at rho_f cp_f|q|/(rho_s cp_s), too fast. k(e) and rhocp_mix(e) key on
    // compaction_flow for this.
    cf_cp_f = ::cf_cp_f(p);
    fluid_conductivity = p.mat.fluid_conductivity;
    failure_pressure_coefficients = p.mat.failure_pressure_coeff;
    grain_compressibility = p.mat.grain_compressibility;
    // Finite-density transport requires one common fluid. Keep uniform
    // coefficients scalar across interfaces as well as in pure elements.
    if (finite_density && nmat > 1) {
        for (auto *v : {&fluid_rho0, &fluid_alpha, &fluid_visc, &fluid_heat_capacity,
                        &fluid_bulk_modulus, &grain_compressibility}) {
            if (v->size() > 1 && std::all_of(v->begin()+1,v->end(),[v](double x){return x==v->front();}))
                v->resize(1);
        }
    }
    // An empty list (a Param not built by the input reader) means saturated.
    for (int m = 0; m < nmat; ++m)
        saturation_laws.push_back(p.mat.pore_saturation_option.empty()
            ? SaturationLaw{saturation_full, 0, 0, 0}
            : SaturationLaw{p.mat.pore_saturation_option[m], p.mat.pore_saturation_alpha[m],
                        p.mat.pore_saturation_n[m], p.mat.pore_saturation_residual[m]});
    if (finite_density && has_partial_saturation) {
        for (int m = 0; m < nmat; ++m) {
            const auto &law = saturation_laws[m];
            if (law.model != saturation_van_genuchten || law.n == 2) continue;
            if (retention_integrals.empty()) retention_integrals.resize(nmat);
            retention_integrals[m].initialize(law.n);
        }
    }
    // Rate-and-state friction parameters
    direct_a = p.mat.direct_a;
    evolution_b = p.mat.evolution_b;
    characteristic_velocity = p.mat.characteristic_velocity;
    characteristic_distance = p.mat.characteristic_distance;

    // Cache the material-only creep terms with the grouping used by visc(), so the
    // result is bit-identical at opt <= 2.
    {
        const int nm = nmat;   // == visc_exponent.size(); nmat is the bound visc() loops to
        visc_pow_edot.resize(nm);
        visc_coef_term.resize(nm);
        visc_nR.resize(nm);
        for (int m = 0; m < nm; ++m) {
            visc_pow_edot[m] = 1 / visc_exponent[m] - 1;
            const double pow1 = -1 / visc_exponent[m];
            visc_coef_term[m] = pow_safe(log_table, 0.75 * visc_coefficient[m], pow1);
            visc_nR[m] = visc_exponent[m] * gas_constant;
        }
    }

    const Mat& mat = p.mat;
    const bool ti_rheology = !mat.ti_stiffness.empty() || !mat.ti_viscosity_ratios.empty();
    const bool own_permeability = shapes_differ(mat.permeability_shapes);
    const bool own_conductivity = shapes_differ(mat.conductivity_shapes);
    if (ti_rheology || own_permeability || own_conductivity) {
        anisotropy = new MaterialAnisotropy;
        if (own_permeability)
            for (const auto& components : mat.permeability_shapes)
                anisotropy->resistance.push_back(
                    diffusion_shape(inverse_spd(diffusion_matrix(DiffusionShape(components)))));
        if (own_conductivity)
            for (const auto& components : mat.conductivity_shapes)
                anisotropy->conduction.emplace_back(components);
    }
    if (ti_rheology) {
        MaterialAnisotropy& a = *anisotropy;
        a.rheology = true;
        a.love = mat.ti_stiffness;
        for (int m = 0; m < nmat; ++m) {
            std::array<double, FULL_NDIMS> ratios = {1, 1, 1};
            if (!mat.ti_viscosity_ratios.empty())
                std::copy_n(&mat.ti_viscosity_ratios[std::size_t(m) * FULL_NDIMS], FULL_NDIMS, ratios.begin());
            const auto& n = mat.ti_axes[m];
            int group = m;
            for (int k = 0; k < m && group == m; ++k) {
                const auto& other = mat.ti_axes[k];
                if (other == n || (other[0] == -n[0] && other[1] == -n[1] && other[2] == -n[2]))
                    group = a.axis_group[k];
            }
            a.axis_group.push_back(group);
            a.to_axis.push_back(axis_frame(mat.ti_axes[m].data()));
            a.mode_ratios.push_back(ratios);
            KelvinMatrix stiffness;
            std::array<KelvinMatrix, FULL_NDIMS> mode_fluidity;
            ti_operators(mat.ti_axes[m].data(), mat.ti_stiffness.empty() ? TIStiffness{} : mat.ti_stiffness[m],
                         stiffness, mode_fluidity);
            if (!mat.ti_stiffness.empty()) a.stiffness.push_back(stiffness);
            if (rheol_type == rh_maxwell) a.mode_fluidity.push_back(mode_fluidity);
        }
    }
    refresh_elem_cache();
}


double MatProps::material_weight(int e, int material) const
{
    return material_fractions ? (*material_fractions)[e][material] : elemmarkers[e][material];
}

double MatProps::material_weight_sum(int e) const
{
    if (material_fractions) {
        const auto &fractions = (*material_fractions)[e];
        return std::accumulate(fractions.begin(), fractions.end(), 0.);
    }
    const auto &counts = elemmarkers[e];
    return std::accumulate(counts.begin(), counts.end(), 0);
}


int MatProps::single_value(const double_vec &values, int e, const double_vec *porosity) const
{
    if (values.size() == 1) return 0;
    if (sole_material.empty() || values.size() != std::size_t(nmat)) return -1;
    const int m = sole_material[e];
    return m >= 0 && porosity && (*porosity)[m] == 0 ? 0 : m;
}

double MatProps::arithmetic_property(const double_vec &values, int e,
                                     const double_vec *porosity) const
{
    const int m = single_value(values,e,porosity);
    if (m >= 0) return values[m];
    return material_fractions ? arithmetic_mean(values, (*material_fractions)[e], porosity)
                              : arithmetic_mean(values, elemmarkers[e], porosity);
}

double MatProps::harmonic_property(const double_vec &values, int e,
                                   const double_vec *porosity) const
{
    const int m = single_value(values,e,porosity);
    if (m >= 0) return values[m];
    return material_fractions ? harmonic_mean(values, (*material_fractions)[e], porosity)
                              : harmonic_mean(values, elemmarkers[e], porosity);
}

/* Compare the marker counts, or the material volume fractions, to rebuild the
 * means of only the elements whose weights moved. */
bool MatProps::refresh_elem_cache(const int_vec *elements)
{
    const int nelem = elemmarkers.size();

    // A size change means a new mesh: nothing about the old contents survives it.
    if (int(cache_props.size()) != nelem * MP_STRIDE) {
        elements = nullptr;
        cache_props.resize(std::size_t(nelem) * MP_STRIDE);
        if (created_pores) pore_frames.resize(nelem);
        if (finite_density && nmat > 1) sole_material.resize(nelem);
        if (material_fractions)
            cache_fractions.assign(std::size_t(nelem) * nmat, -1.);
        else
            cache_markers.assign(std::size_t(nelem) * nmat, -1);
    }

    // Compare while copying. On most steps no weight moves and nothing is rebuilt.
    const double_vec2D *fractions = material_fractions;
    const int count = elements ? elements->size() : nelem;
    const int *ids = elements ? elements->data() : nullptr;
    int changed = 0;
#ifndef ACC
    #pragma omp parallel for default(none) firstprivate(count, ids, fractions) reduction(|:changed)
#endif
    // Synchronous: the caller reads the means and the result on the host.
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(|:changed)
    for (int k = 0; k < count; ++k) {
        const int e = ids ? ids[k] : k;
        int moved = 0;
        for (int m = 0; m < nmat; ++m) {
            const std::size_t i = std::size_t(e) * nmat + m;
            if (fractions) {
                const double v = (*fractions)[e][m];
                if (cache_fractions[i] != v) { cache_fractions[i] = v; moved = 1; }
            } else {
                const int v = elemmarkers[e][m];
                if (cache_markers[i] != v) { cache_markers[i] = v; moved = 1; }
            }
        }
        if (!moved) continue;
        changed = 1;
        if (!sole_material.empty()) {
            int only = -1;
            for (int m = 0; m < nmat; ++m) {
                if (!material_weight(e,m)) continue;
                if (only >= 0) { only = -1; break; }
                only = m;
            }
            sole_material[e] = only;
        }
        double* c = &cache_props[std::size_t(e) * MP_STRIDE];
        c[MPC_BULKM]      = harmonic_property(bulk_modulus, e);
        c[MPC_SHEARM]     = harmonic_property(shear_modulus, e);
        c[MPC_PHI0]      = arithmetic_property(porosity0, e);
        if (created_pores) pore_frames[e] = intact_frame(e);
        c[MPC_ALPHA_BIOT] = arithmetic_property(biot_coeff, e);
        c[MPC_FAILURE_PRESSURE] = arithmetic_property(failure_pressure_coefficients, e);
        c[MPC_CP]         = arithmetic_property(heat_capacity, e);
        c[MPC_K]          = arithmetic_property(therm_cond, e);
        // Stored as the compressibility, so beta_fluid() is a plain load like the others.
        c[MPC_BETA_FLUID] = 1.0 / harmonic_property(fluid_bulk_modulus, e,
            has_nonporous_material ? &porosity0 : nullptr);
    }
    if (changed && created_pores)
        has_opening_material = std::any_of(pore_frames.begin(), pore_frames.end(),
                                            [](const PoreFrame &f) { return f.weight > 0; });
    if (changed && has_partial_saturation) {
        int active = 0;
#ifndef ACC
        #pragma omp parallel for default(none) firstprivate(nelem) reduction(|:active)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(|:active)
        for (int e = 0; e < nelem; ++e)
            for (int m = 0; m < nmat; ++m)
                active |= saturation_laws[m].model != saturation_full && material_weight(e,m) > 0;
        active_retention = active;
    }
    if (changed && anisotropy) refresh_anisotropy(nelem);
    return changed;
}


MatProps::~MatProps()
{
    #pragma acc exit data delete(rho0,expansivity,bulk_modulus,shear_modulus,visc_exponent)
    #pragma acc exit data delete(visc_coefficient,visc_activation_energy,visc_activation_volume)
    #pragma acc exit data delete(heat_capacity,fluid_heat_capacity,therm_cond,pls0,pls1,cohesion0)
    #pragma acc exit data delete(friction_angle0,friction_angle1,dilation_angle0,dilation_angle1)

    // Deleting hydraulic properties
    #pragma acc exit data delete(porosity0,hydraulic_perm,fluid_rho0,fluid_alpha,fluid_bulk_modulus,fluid_visc,biot_coeff,grain_compressibility,failure_pressure_coefficients)
    #pragma acc exit data delete(permeability_exponent,permeability_reference_porosity,critical_state_porosity)
    #pragma acc exit data delete(pore_recovery_time,pore_recovery_temperature,pore_recovery_energy)
    // Deleting rate-and-state friction properties
    #pragma acc exit data delete(direct_a,evolution_b,characteristic_velocity,characteristic_distance)
    // #pragma acc exit data delete(static_friction_coefficient)
    delete anisotropy;
}


DrainedFrame FrameCurve::at(double phi) const
{
    if (phi == 0) return {ks,gs,0};
    if (phi >= limit) return {0,0,1};
    const double bs = gs/ks, B = .75;
    if (quadratic()) {
        const double c = phi/limit, factor = (1-c)*(1-c);
        return {ks*factor,gs*factor,c*(2-c)};
    }
    // y = log(Gs/G). The derivative of the scalar residual lies in [0.8,1.2].
    const double t = -std::log1p(-phi/limit);
    // Avoid subtracting nearly equal terms as beta approaches B.
    double y = 2*t;
    for (int i = 0; i < 5; ++i) {
        const double db = (bs-B)*std::expm1(-.6*y);
        const double beta = db > -.5*bs ? bs+db : B+(bs-B)*std::exp(-.6*y);
        const double log_ratio = db > -.5*bs ? std::log1p(db/(bs+B)) : std::log((beta+B)/(bs+B));
        y -= (y-2*t+log_ratio/3)/(1+.2*(B-beta)/(beta+B));
    }
    const double db = (bs-B)*std::expm1(-.6*y);
    const double log_k = -y-(db > -.5*bs ? std::log1p(db/bs) :
                             std::log((B+(bs-B)*std::exp(-.6*y))/bs));
    return {ks*std::exp(log_k),gs*std::exp(-y),-std::expm1(log_k)};
}

// Tabulate x(phi) = integral dphi/(alpha(phi)-phi) once per material.
// Knots are geometric near either singular endpoint. Four-point Gauss
// quadrature and quintic Hermite inversion keep mass and its tangent paired.
void MatProps::prepare_storage()
{
    offsets.push_back(0);
    for (int m = 0; m < nmat; ++m) {
        const auto &c = frames[m];
        const double ref = porosity0[m] > 0 ? porosity0[m] : c.limit/2;
        if (c.limit > 0 && !c.quadratic()) {
            auto sample = [&](double phi, double x) {
                const auto f = c.at(phi);
                const double slope = f.biot-phi;
                const double derivative = f.bulk/c.ks*(1+.75*f.bulk/f.shear)/(c.limit-phi);
                return PoreSample{x,phi,slope,slope*(derivative-1),f.bulk,f.shear};
            };
            const auto origin = sample(ref,0);
            auto extend = [&](int sign) {
                auto last = origin;
                const double scale = c.limit*std::min(1.,c.gs/c.ks);
                while (sign < 0 ? last.phi > 1e-13*scale : last.phi < c.limit) {
                    const double distance = c.limit-last.phi;
                    const double step = .008*std::min(last.phi, c.limit == 1 ? distance :
                                                     std::max(distance,.001*c.limit));
                    const double phi = sign < 0 ? last.phi-step :
                        std::min(last.phi+step,std::nextafter(c.limit,0.));
                    if (phi == last.phi) break;
                    const double h = (phi-last.phi)/2;
                    auto integrand = [&](double z) {
                        const double p = last.phi+h*(1+z);
                        return 1/(c.at(p).biot-p);
                    };
                    constexpr double a = .3399810435848563, b = .8611363115940526;
                    const double dx = h*(.6521451548625461*(integrand(-a)+integrand(a))+
                                         .3478548451374539*(integrand(-b)+integrand(b)));
                    if (!(sign*dx > 0 && std::isfinite(dx)))
                        die(EXIT_CONFIG_VALUE,"Invalid DEM pore-strain integral.");
                    last = sample(phi,last.x+dx);
                    samples.push_back(last);
                }
            };
            extend(-1);
            std::reverse(samples.begin()+offsets.back(),samples.end());
            samples.push_back(origin);
            extend(1);
        }
        offsets.push_back(samples.size());
    }
}

MatProps::StoragePoint MatProps::material_state(int m, double x) const
{
    const auto &c = frames[m];
    const double ref = porosity0[m];
    if (ref == 0) return {0,0};
    if (x == 0) return {ref,biot_coeff[m]};
    if (c.limit == 0) {
        const double a = biot_coeff[m], p = advance_porosity(ref,a,ref,x);
        return {p,pore_coupling(ref,a,p)};
    }
    return curve_state(m,x);
}

// G/K = 3/4 gives a logistic pore-volume equation.
#pragma acc routine seq
static inline MatProps::StoragePoint quadratic_storage(const FrameCurve &c, double ref, double x)
{
    const double cap = c.limit*(2-c.limit);
    const double p = cap/(1+((cap-ref)/ref)*std::exp(-(2/c.limit-1)*x));
    const double fraction = p/c.limit;
    return {p,fraction*(2-fraction)};
}

MatProps::StoragePoint MatProps::curve_state(int m, double x, int *interval) const
{
    const auto &c = frames[m];
    if (c.quadratic()) return quadratic_storage(c,porosity0[m],x);
    int lo = offsets[m], hi = offsets[m+1]-1;
    if (x <= samples[lo].x) {
        const auto &a = samples[lo];
        const double rate = a.slope/a.phi, p = a.phi*std::exp(rate*(x-a.x));
        return {p,(1+rate)*p};
    }
    if (x >= samples[hi].x) return {c.limit,1};
    while (hi-lo > 1) {
        const int mid = lo+(hi-lo)/2;
        if (x < samples[mid].x) hi = mid;
        else lo = mid;
    }
    if (interval) *interval = lo;
    const auto &a = samples[lo], &b = samples[hi];
    const double h = b.x-a.x, t = (x-a.x)/h;
    const double v = a.slope*h, w = a.curvature*h*h/2;
    const double d = (b.phi-a.phi)-v-w, u = b.slope*h-v-2*w, z = b.curvature*h*h/2-w;
    const double c3 = 10*d-4*u+z, c4 = -15*d+7*u-2*z, c5 = 6*d-3*u+z;
    const double p = a.phi+t*(v+t*(w+t*(c3+t*(c4+t*c5))));
    const double slope = (v+t*(2*w+t*(3*c3+t*(4*c4+5*t*c5))))/h;
    return {p,p+slope};
}

MatProps::StoragePoint MatProps::host_state(int e, double x) const
{
    if (frames.empty()) {
        const double ref = phi0(e), a = existing_biot(e), p = advance_porosity(ref,a,ref,x);
        return {p,pore_coupling(ref,a,p)};
    }
    const int m = nmat == 1 ? 0 : sole_material[e];
    if (m >= 0) return material_state(m,x);
    double phi = 0, a = 0, total = 0;
    for (int i = 0; i < nmat; ++i) {
        const double w = material_weight(e,i);
        if (!w) continue;
        const auto state = material_state(i,x);
        phi += w*state.phi;
        a += w*state.coupling;
        total += w;
    }
    return {phi/total,a/total};
}

double MatProps::curve_coordinate(int m, double phi) const
{
    const auto &c = frames[m];
    if (c.quadratic()) {
        const double cap = c.limit*(2-c.limit), ref = porosity0[m];
        return std::log((phi/ref)*((cap-ref)/(cap-phi)))/(2/c.limit-1);
    }
    int lo = offsets[m], hi = offsets[m+1]-1;
    const auto &first = samples[lo];
    if (phi <= first.phi)
        return first.x+std::log(phi/first.phi)*first.phi/first.slope;
    while (hi-lo > 1) {
        const int mid = lo+(hi-lo)/2;
        if (phi < samples[mid].phi) hi = mid;
        else lo = mid;
    }
    const auto &a = samples[lo], &b = samples[hi];
    double x = a.x+(phi-a.phi)*(b.x-a.x)/(b.phi-a.phi);
    for (int i = 0; i < 3; ++i) {
        const auto s = curve_state(m,x);
        if (s.phi == phi) break;
        x += (phi-s.phi)/(s.coupling-s.phi);
    }
    return x;
}

// Invert only on remap and when adding a plastic pore-volume increment.
double MatProps::pore_coordinate(int e, double phi) const
{
    if (frames.empty()) return biot_pore_strain(phi0(e),existing_biot(e),phi);
    if (phi == phi0(e)) return 0;
    const int m = nmat == 1 ? 0 : sole_material[e];
    if (m >= 0 && frames[m].limit > 0 && phi > 0 && phi < frames[m].limit)
        return curve_coordinate(m,phi);
    double lo = -1, hi = 1;
    while (host_state(e,lo).phi > phi && lo > -1024) lo *= 2;
    while (host_state(e,hi).phi < phi && hi < 1024) hi *= 2;
    if (!(host_state(e,lo).phi <= phi && phi <= host_state(e,hi).phi))
        return std::numeric_limits<double>::quiet_NaN();
    double x = 0;
    for (int i = 0; i < 64; ++i) {
        const auto s = host_state(e,x);
        if (s.phi == phi) break;
        if (s.phi > phi) hi = x;
        else lo = x;
        const double trial = x+(phi-s.phi)/(s.coupling-s.phi);
        x = trial > lo && trial < hi ? trial : .5*(lo+hi);
    }
    return x;
}

double MatProps::opened_biot(int e, double pore) const
{
    const auto frame = pore_frame(e);
    if (!pore || !frame.weight) return 0;
    const double phi = pore/frame.weight;
    const int only = nmat == 1 ? 0 : sole_material[e];
    if (only >= 0) return frames[only].at(phi).biot;
    double a = 0, total = 0;
    for (int m = 0; m < nmat; ++m) {
        const double w = material_weight(e,m);
        total += w;
        if (!w || porosity0[m] > 0) continue;
        a += w*frames[m].at(phi).biot;
    }
    return a/total;
}

// Each intact constituent starts at the same local trial fraction.
// Integrate its elastic shift on the calibrated host curve.
MatProps::StoragePoint MatProps::opened_state(int e, double pore, double dx) const
{
    const auto f = pore_frame(e);
    const double ref = pore/f.weight;
    const int only = nmat == 1 ? 0 : sole_material[e];
    const int first = only < 0 ? 0 : only, end = only < 0 ? nmat : only+1;
    double total = 0, phi = 0, coupling = 0;
    for (int m = first; m < end; ++m) {
        const double w = only < 0 ? material_weight(e,m) : 1;
        total += w;
        if (!w || porosity0[m] > 0) continue;
        const auto &c = frames[m];
        if (ref >= c.limit) return {std::numeric_limits<double>::quiet_NaN(),0};
        const auto s = c.quadratic() ? quadratic_storage(c,ref,dx) : curve_state(m,curve_coordinate(m,ref)+dx);
        phi += w*s.phi;
        coupling += w*s.coupling;
    }
    return {phi/total,coupling/total};
}

// A pressure bracket may probe the endpoint. The accepted state must
// remain in the range of the solid mechanics equations.
bool MatProps::frame_valid(int e) const
{
    const int only = nmat == 1 ? 0 : sole_material[e];
    for (int m = only < 0 ? 0 : only; m < (only < 0 ? nmat : only+1); ++m) {
        const auto &c = frames[m];
        if (!c.limit || (only < 0 && !material_weight(e,m))) continue;
        if (porosity0[m] > 0) {
            const double p = material_state(m,strain_at(e)).phi;
            if (!(p > 0 && p < c.limit)) return false;
        } else {
            const double bound = pore_frame(e).weight*c.limit;
            for (int j = 0; j < NODES_PER_ELEM; ++j)
                if (!((*created_pores)[e*NODES_PER_ELEM+j] < bound)) return false;
        }
    }
    return true;
}

// Quintic Hermite on the same interval as the storage inverse.
// dF/dphi = -F*q/(limit-phi). dq is (limit-phi)*dq/dphi.
#pragma acc routine seq
static inline double frame_interpolant(double t, double ha, double hb,
                                       double a, double qa, double dqa,
                                       double b, double qb, double dqb)
{
    const double v = -a*qa*ha, w = .5*a*ha*ha*(qa*(qa-1)-dqa);
    const double d = b-a-v-w, u = -b*qb*hb-v-2*w;
    const double z = .5*b*hb*hb*(qb*(qb-1)-dqb)-w;
    return a+t*(v+t*(w+t*(10*d-4*u+z+t*(-15*d+7*u-2*z+t*(6*d-3*u+z)))));
}

DrainedFrame MatProps::sample_frame(int m, int interval, const StoragePoint &s) const
{
    const auto &c = frames[m];
    const auto &a = samples[interval], &b = samples[interval+1];
    // Inside the final, uniformly spaced tail, use the analytic curve.
    if (c.limit-a.phi < .001*c.limit) return c.at(s.phi);
    const double h = b.phi-a.phi, ha = h/(c.limit-a.phi), hb = h/(c.limit-b.phi);
    const double ra = a.bulk/a.shear, rb = b.bulk/b.shear;
    const double t = (s.phi-a.phi)/h;
    const double va = 1/(9*ra+8), vb = 1/(9*rb+8);
    const double qa = 5*(3*ra+4)*va, qb = 5*(3*rb+4)*vb;
    const double dqa = -60*va*va*ra*(qa-1-.75*ra);
    const double dqb = -60*vb*vb*rb*(qb-1-.75*rb);
    const double g = frame_interpolant(t,ha,hb,a.shear,qa,dqa,b.shear,qb,dqb);
    // The spherical DEM invariant G/K - 3/4 is proportional to G^(3/5).
    // Its slope stays bounded even when K varies rapidly relative to G.
    const double beta = .75+frame_interpolant(t,ha,hb,1/ra-.75,.6*qa,.6*dqa,
                                                       1/rb-.75,.6*qb,.6*dqb);
    return {g/beta,g,s.coupling};
}

// Evaluate the same tangent at a material's initial and current pore volume.
// Mechanical mixing retains the harmonic mean of the constituent stiffnesses.
DrainedFrame MatProps::drained_frame(int e) const
{
    const auto f = elastic_frame(e,strain_at(e),created_porosity(e),false);
    return {f.bulk,f.shear,f.coupling};
}

MatProps::ElasticFrame MatProps::elastic_frame(int e, double x, double opened, bool derivative) const
{
    const double share = pore_frame(e).weight;
    const double open = share ? opened/share : 0;
    const int only = nmat == 1 ? 0 : sole_material[e];
    const int first = only < 0 ? 0 : only, end = only < 0 ? nmat : only+1;
    double k = 0, g = 0, a = 0, total = 0, dg = 0, gap = 0, pore = 0;
    for (int m = first; m < end; ++m) {
        const double w = only < 0 ? material_weight(e,m) : 1;
        if (w == 0) continue;
        int interval = -1;
        const auto s = x != 0 && porosity0[m] > 0 && frames[m].limit > 0 ?
            curve_state(m,x,&interval) : material_state(m,x);
        const double phi = porosity0[m] ? s.phi : open;
        DrainedFrame f = {bulk_modulus[m],shear_modulus[m],biot_coeff[m]};
        if (phi != porosity0[m]) {
            if (frames[m].limit > 0) f = interval >= 0 ? sample_frame(m,interval,s) : frames[m].at(phi);
            else if (s.coupling != f.biot && f.biot < 1) {
                f.bulk *= (1-s.coupling)/(1-f.biot);
                f.biot = s.coupling;
            }
        }
        double slope = 0;
        if (derivative && phi > 0 && phi < frames[m].limit) {
            const double q = 5*(3*f.bulk+4*f.shear)/(9*f.bulk+8*f.shear);
            slope = -f.shear*q/(frames[m].limit-phi);
        }
        if (only >= 0) return {f.bulk,f.shear,slope,f.biot,phi};
        k += w/f.bulk;
        g += w/f.shear;
        a += w*f.biot;
        pore += w*phi;
        total += w;
        if (derivative) {
            gap += w*(f.biot-phi);
            dg += w*slope*(f.biot-phi)/(f.shear*f.shear);
        }
    }
    // Differentiate both the harmonic shear modulus and the volume mean
    // of the pore fractions along the same common strain coordinate.
    return {total/k,total/g,gap > 0 ? total*total*dg/(g*g*gap) : 0,a/total,pore/total};
}

double MatProps::bulkm(int e) const
{
    if (!frames.empty()) return drained_frame(e).bulk;
    double dry = cache_props[std::size_t(e) * MP_STRIDE + MPC_BULKM];
    if (finite_density && phi0(e) > 0 && (*pore_strain)[e] < 0) {
        const double a = existing_biot(e), current = host_coupling(e);
        const auto frame = pore_frame(e);
        const double share = 1-frame.weight;
        if (current < a && a < share) {
            // Change only host compliance, retaining its finite grain modulus.
            const double intact = frame.weight*frame.beta;
            dry = 1/(intact+(1/dry-intact)*(share-a)/(share-current));
        }
    }
    return dry;
}


double MatProps::shearm(int e) const
{
    if (!frames.empty()) return drained_frame(e).shear;
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_SHEARM];
}

const DiffusionShape& MatProps::permeability_shape_at(int e) const
{
#ifndef ACC
    if (anisotropy && !anisotropy->permeability.empty()) return anisotropy->permeability[e];
#endif
    return permeability_shape;
}

const DiffusionShape& MatProps::conductivity_shape_at(int e) const
{
#ifndef ACC
    if (anisotropy && !anisotropy->conductivity.empty()) return anisotropy->conductivity[e];
#endif
    return conductivity_shape;
}

double MatProps::ti_stiffness_bound(int e) const
{
    return anisotropy->stiffness_bound[e];
}

double MatProps::ti_min_viscosity_ratio(int e) const
{
    return anisotropy->min_ratio[e];
}

MatProps::CreepState MatProps::creep_state(int e) const
{
    const double min_strain_rate = 1e-30;

    // average temperature of this element
    double T = 0;
    ConstConnAccessor conn = connectivity[e];
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        T += temperature[conn[i]];
    }
    T /= NODES_PER_ELEM;

    // pressure, positive in compression
    const double pressure = -mean_normal_stress(stress[e], stressyy ? &(*stressyy)[e] : nullptr);

    // strain-rate
    double edot = second_invariant(strain_rate[e]);
    // min strain rate to prevent viscosity -> inf
    edot = std::max(edot, min_strain_rate);
    return {T, pressure, edot};
}

double MatProps::material_visc(int m, CreepState state) const
{
    // A fixed viscosity, else the Chen and Morgan (1990, JGR) power law.
    if (static_cast<double>(visc_fixed[m]) > 0.0) return visc_fixed[m];
    const double T = state.temperature, edot = state.rate;
    return 0.25 * pow_safe(log_table, edot, visc_pow_edot[m]) * visc_coef_term[m]
         * std::exp((visc_activation_energy[m] + visc_activation_volume[m] * state.pressure)
         / (visc_nR[m] * T)) * 1e6;
}

double MatProps::visc(int e) const
{
    const auto state = creep_state(e);
    double result = 0;
    double n = 0.;

    for (int m=0; m<nmat; m++) {
        // Absent materials add 0/visc0 == 0, so the skip is exact, and it keeps
        // visc0 == 0 from contributing a NaN.
        const double weight = material_weight(e, m);
        if (weight == 0) continue;

        result += weight / material_visc(m, state);
        n += weight;
    }

    double visc = n / result;

    // applying min & max limits
    visc = std::clamp(visc, visc_min, visc_max);

    // Compaction flow (McKenzie) melt-weakening: the pore melt weakens the SOLID MATRIX shear viscosity via
    // the framework exp(-alpha_phi*phi) law. porosity here is the melt fraction phi (compaction_flow.cxx).
    // IMPORTANT: do NOT collapse the matrix shear viscosity toward the pore-fluid viscosity eta_f.
    // In McKenzie compaction-flow the matrix and melt have SEPARATE viscosities -- eta_f (mat.fluid_visc) governs the
    // Darcy segregation (compute_darcy_flux) and is already used there; the connected solid matrix
    // does NOT itself become the melt. Flooring the matrix shear at eta_f (=O(10) Pa.s) drives the
    // high-phi surface elements to NEAR-FLUID values when a porosity wave arrives, which the Lagrangian
    // solid solver cannot sustain through remeshing (velocity NaN at the next remesh).
    // So weaken the matrix but FLOOR at a solver-stable mechanical viscosity
    // (control.compaction_weakened_viscosity_floor below), well above eta_f. The compaction viscosity zeta and pf
    // relaxation inherit this floor too, which also keeps tau = S_f*zeta from collapsing below dt.
    // Same gate as rho(): the matrix weakening follows the melt mode, not the Darcy flag,
    // so a frozen-in blob (compaction-flow off) keeps the same matrix rheology as the segregating run.
    if (melt_porosity) {
        double phi = (*porosity)[e];
        if (phi > 0.0) {
            // framework weakening only (no suspension collapse to fluid); floored at
            // control.compaction_weakened_viscosity_floor (it binds above phi = ln(eta_s/floor)/alpha_phi and then sets
            // zeta and delta_c, so it is a swept parameter, not an anonymous guard)
            visc = visc * std::exp(-porosity_weakening * phi);
            visc = std::min(std::max(visc, compaction_weakened_viscosity_floor), visc_max);
        }
    }

    return visc;
}

// Material mixture of the fluidities of the materials in element e: add(m,
// weight) adds the fluidity of material m at unit viscosity with that weight,
// and scale(factor) rescales the sum. The weights are the material fractions over
// the material viscosities, taken relative to the smallest viscosity so that
// none overflows, and scaled to sum to one. Returns the harmonic-mean viscosity
// limited to [visc_min, visc_max]; the sum divided by it is the element
// fluidity.
template <class Add, class Scale>
double MatProps::mix_fluidity(int e, Add add, Scale scale) const
{
    const auto state = creep_state(e);
    const double total = material_weight_sum(e);
    RunningMinimum viscosity;
    double weight_sum = 0;
    for (int m = 0; m < nmat; ++m) {
        const double fraction = total ? material_weight(e, m) / total : double(m == 0);
        if (fraction == 0) continue;
        const double eta = std::max(material_visc(m, state), std::numeric_limits<double>::denorm_min());
        const double rescale = viscosity.update(eta);
        weight_sum *= rescale;
        scale(rescale);
        const double weight = fraction * viscosity.relative(eta);
        weight_sum += weight;
        add(m, weight);
    }
    scale(1 / weight_sum);
    return std::clamp(viscosity.reference / weight_sum, visc_min, visc_max);
}

// Stress increment of the TI law on the Kelvin basis: elastic, or Maxwell with
// the dashpot at the midpoint stress. The element fluidity is the mixture
// of the fluidities of its materials, each mode taken relative to the smallest
// viscosity ratio among them so that no reciprocal overflows. Materials about
// one axis share the mode projectors, so an element of one axis group mixes
// each mode viscosity harmonically and takes the closed form in its axis frame.
// An element that mixes groups solves the 6 x 6 system.
KelvinVector MatProps::ti_stress_increment(int e, const KelvinVector& strain, const KelvinVector& old,
                                           double dt, double pressure_shift, double& viscosity,
                                           double* viscous_work) const
{
    const MaterialAnisotropy& a = *anisotropy;
    const int form = a.element_form[e];
    const bool maxwell = rheol_type == rh_maxwell;
    if (viscous_work && !maxwell) *viscous_work = 0;
    if (form >= 0) {
        double mode_eta[FULL_NDIMS];
        if (maxwell) {
            double mode_mean[FULL_NDIMS] = {};
            RunningMinimum ratio[FULL_NDIMS];
            viscosity = mix_fluidity(e,
                [&](int m, double weight) {
                    for (int i = 0; i < FULL_NDIMS; ++i) {
                        const double r = a.mode_ratios[m][i];
                        mode_mean[i] *= ratio[i].update(r);
                        mode_mean[i] += weight * ratio[i].relative(r);
                    }
                },
                [&](double factor) { for (double& value : mode_mean) value *= factor; });
            for (int i = 0; i < FULL_NDIMS; ++i) mode_eta[i] = viscosity * ratio[i].reference / mode_mean[i];
        }
        const KelvinVector local_old = rotate_kelvin(a.to_axis[form], old, false);
        const KelvinVector local = local_ti_increment(
            a.element_love[e], rotate_kelvin(a.to_axis[form], strain, false), local_old,
            dt, maxwell ? mode_eta : nullptr, pressure_shift);
        if (viscous_work && maxwell) {
            // Squared Kelvin projections onto the three dashpot modes.
            const auto s = deviatoric_midpoint(local_old, local);
            const double in_plane = s[0] - s[1];
            const double extension = s[2] - 0.5 * (s[0] + s[1]);
            *viscous_work = (0.5 * dt / mode_eta[0]) * (s[4]*s[4] + s[5]*s[5]) +
                           (0.5 * dt / mode_eta[1]) * (0.5*in_plane*in_plane + s[3]*s[3]) +
                           (dt / 3 / mode_eta[2]) * extension*extension;
        }
        return rotate_kelvin(a.to_axis[form], local, true);
    }
    const auto& elastic = a.mixed_operator[-1 - form];
    KelvinVector rhs{};
    if (!maxwell) {
        for (int i = 0; i < KELVIN_DIM; ++i) {
            rhs[i] = pressure_shift * identity[i];
            for (int j = 0; j < KELVIN_DIM; ++j) rhs[i] += elastic[i][j] * strain[j];
        }
        return rhs;
    }

    KelvinMatrix fluidity{};
    const double min_ratio = a.min_ratio[e];
    const auto scale = [&](double factor) {
        for (auto& row : fluidity)
            for (double& value : row) value *= factor;
    };
    viscosity = mix_fluidity(e,
        [&](int m, double weight) {
            const auto& r = a.mode_ratios[m];
            for (int i = 0; i < FULL_NDIMS; ++i)
                add_scaled(fluidity, weight * (min_ratio / r[i]), a.mode_fluidity[m][i]);
        },
        scale);

    // (C^-1 + dt M/2) dS = dE - dt M S_old + C^-1 dP I.
    // The sum above holds M scaled by the reference mode viscosity.
    const double dt_over_eta = dt / (viscosity * min_ratio);
    KelvinMatrix system = elastic;
    add_scaled(system, 0.5 * dt_over_eta, fluidity);
    for (int i = 0; i < KELVIN_DIM; ++i) {
        rhs[i] = strain[i];
        for (int j = 0; j < KELVIN_DIM; ++j)
            rhs[i] += pressure_shift * elastic[i][j] * identity[j] -
                dt_over_eta * fluidity[i][j] * old[j];
    }
    const auto increment = solve_cholesky(cholesky(system), rhs);
    if (viscous_work) {
        const auto s = deviatoric_midpoint(old, increment);
        double quadratic = 0;
        for (int i = 0; i < KELVIN_DIM; ++i) {
            double rate = 0;
            for (int j = 0; j < KELVIN_DIM; ++j) rate += fluidity[i][j] * s[j];
            quadratic += s[i] * rate;
        }
        // The fluidity is positive semidefinite; rounding near its null space
        // can make the work negative.
        const double work = dt_over_eta * quadratic;
        *viscous_work = std::isfinite(work) ? std::max(work, 0.0) : work;
    }
    return increment;
}


// Dynamic friction coefficient from the static friction angle and the rate
// and state terms.
static double rsf_coefficient(double static_friction_angle, const double terms[2])
{
    const double mu_0 = std::tan(DEG2RAD * static_friction_angle);
    return std::max(mu_0 + terms[0] + terms[1], 1e-6);
}

// The material vectors hold nmat entries (get_numbers expands one value
// for all), so they are indexed directly here, on every element's path.
MatProps::Weakening MatProps::weakening_means(int e, double pls) const
{
    double c, f, d, h;
    c = f = d = h = 0;
    double n = 0.;
    for (int m=0; m<nmat; m++) {
        const double k = material_weight(e, m);
        if (k == 0) continue;
        n += k;
        if (pls < pls0[m]) {
            // no weakening yet
            c += cohesion0[m] * k;
            f += friction_angle0[m] * k;
            d += dilation_angle0[m] * k;
        }
        else if (pls < pls1[m]) {
            // linear weakening
            const double p = (pls - pls0[m]) / (pls1[m] - pls0[m]);
            c += (cohesion0[m] + p * (cohesion1[m] - cohesion0[m])) * k;
            f += (friction_angle0[m] + p * (friction_angle1[m] - friction_angle0[m])) * k;
            d += (dilation_angle0[m] + p * (dilation_angle1[m] - dilation_angle0[m])) * k;
            h += cohesion_slope[m] * k;
        }
        else {
            // saturated weakening
            c += cohesion1[m] * k;
            f += friction_angle1[m] * k;
            d += dilation_angle1[m] * k;
        }
    }
    if (n == 0) return Weakening{0, 0, 0, 0, 0};
    return Weakening{c / n, f / n, d / n, h / n, n};
}

// The piece's angle slopes and end, by the same branches as weakening_means.
void MatProps::complete_piece(int e, StrengthPiece& piece) const
{
    if (piece.has_slopes) return;
    const double pls = piece.pls;
    double df = 0, dd = 0, end = std::numeric_limits<double>::max();
    double n = 0.;
    for (int m=0; m<nmat; m++) {
        const double k = material_weight(e, m);
        if (k == 0) continue;
        n += k;
        if (pls < pls0[m])
            end = std::min(end, pls0[m]);
        else if (pls < pls1[m]) {
            df += friction_slope[m] * k;
            dd += dilation_slope[m] * k;
            end = std::min(end, pls1[m]);
        }
    }
    piece.end = end;
    piece.dfriction = n ? df / n : 0;
    piece.ddilation = n ? dd / n : 0;
    piece.has_slopes = true;
}

MatProps::StrengthPiece MatProps::strength_here(int e, double pls) const
{
    StrengthPiece piece;
    const Weakening w = weakening_means(e, pls);
    piece.cohesion = w.cohesion;
    piece.friction = w.friction;
    piece.dilation = w.dilation;
    piece.element = e;
    piece.dcohesion = w.hardening;
    piece.pls = pls;
    piece.rsf = 0;
    piece.rsf_terms[0] = piece.rsf_terms[1] = 0;
    // complete_piece sets these once the element yields; until then they hold
    // values, so that copying the piece copies no indeterminate ones.
    piece.end = std::numeric_limits<double>::max();
    piece.dfriction = piece.ddilation = 0;
    piece.has_slopes = false;
    finish_piece(piece);
    return piece;
}

MatProps::StrengthPiece MatProps::strength_piece(int e, double pls) const
{
    StrengthPiece piece = strength_here(e, pls);
    complete_piece(e, piece);
    return piece;
}

// The angle factors and the strength at the start of the piece.
void MatProps::finish_piece(StrengthPiece& piece) const
{
    piece.factors = piece_factors(piece, piece.friction, piece.dilation);
    piece.strength = strength_from(piece.cohesion, piece.factors);
}

MatProps::AngleFactors MatProps::piece_factors(const StrengthPiece& piece, double phi,
                                               double psi) const
{
    if (piece.rsf == 1) phi = std::atan(rsf_coefficient(phi, piece.rsf_terms)) / DEG2RAD;
    return angle_factors(piece.element, phi, psi, piece.rsf != 0);
}

void MatProps::rsf_terms(int e, double slip_rate, double state_variable, int state_model,
                         double terms[2]) const
{
    double d_a_avg = 0.0;
    double e_b_avg = 0.0;
    double c_v_avg = 0.0;
    double d_c_avg = 0.0;
    double n = 0.;
    for (int m = 0; m < nmat; ++m) {
        const double k = material_weight(e, m);
        if (k == 0) continue;
        n += k;
        d_a_avg += param_at(direct_a, m) * k;
        e_b_avg += param_at(evolution_b, m) * k;
        c_v_avg += param_at(characteristic_velocity, m) * k;
        d_c_avg += param_at(characteristic_distance, m) * k;
    }
    d_a_avg /= n;
    e_b_avg /= n;
    c_v_avg /= n;
    d_c_avg /= n;

    const double v_eff = rsf_slip_rate_eff(slip_rate);
    const double cv_eff = std::max(c_v_avg, 1e-30);
    const double dc_eff = std::max(d_c_avg, 1e-30);
    const double theta_eff = std::max(state_variable, 1e-30);

    if (state_model == 0) {
        terms[0] = (d_a_avg - e_b_avg) * std::log(v_eff / cv_eff);
        terms[1] = 0;
    } else {
        const double log_v = std::log(v_eff / cv_eff);
        const double log_theta = std::log((cv_eff * theta_eff) / dc_eff);
        terms[0] = d_a_avg * log_v;
        terms[1] = e_b_avg * log_theta;
    }
}

MatProps::Weakening MatProps::plastic_weakening_rsf(int e, double pls, double slip_rate,
                                                    double& dyn_fric_coeff, double state_variable,
                                                    int state_model, bool frozen_history) const
{
    Weakening w = weakening_means(e, pls);
    if (w.weight == 0) {
        w.friction = 0.0;
        dyn_fric_coeff = 0.0;
        return w;
    }

    if (frozen_history) {
        // Initialization solves an instantaneous skeleton correction. Its
        // numerical correction velocity is not a physical RSF slip rate.
        w.friction = std::atan(dyn_fric_coeff) / DEG2RAD;
        return w;
    }

    double terms[2];
    rsf_terms(e, slip_rate, state_variable, state_model, terms);
    const double mu_d = rsf_coefficient(w.friction, terms);
    w.friction = std::atan(mu_d) / DEG2RAD;
    dyn_fric_coeff = mu_d;
    return w;
}

MatProps::StrengthPiece MatProps::rsf_strength_piece(int e, double pls, double slip_rate,
                                                     double state_variable, double dyn_fric_coeff,
                                                     int state_model, bool frozen_history) const
{
    StrengthPiece piece;
    const Weakening w = weakening_means(e, pls);
    piece.cohesion = w.cohesion;
    piece.friction = w.friction;
    piece.dilation = w.dilation;
    piece.element = e;
    piece.dcohesion = w.hardening;
    piece.pls = pls;
    piece.has_slopes = false;
    complete_piece(e, piece);
    if (frozen_history) {
        // The stored coefficient, as in plastic_weakening_rsf.
        piece.rsf = 2;
        piece.rsf_terms[0] = piece.rsf_terms[1] = 0;
        piece.friction = std::atan(dyn_fric_coeff) / DEG2RAD;
        piece.dfriction = 0;
    }
    else {
        piece.rsf = 1;
        rsf_terms(e, slip_rate, state_variable, state_model, piece.rsf_terms);
    }
    finish_piece(piece);
    return piece;
}

MatProps::PiecePoint MatProps::piece_point(const StrengthPiece& piece, double offset) const
{
    const double cohesion = piece.cohesion + piece.dcohesion*offset;
    if (!piece.angles_change()) return PiecePoint{cohesion, piece.factors};
    return PiecePoint{cohesion, piece_factors(piece, piece.friction + piece.dfriction*offset,
                                              piece.dilation + piece.ddilation*offset)};
}

MatProps::Strength MatProps::piece_strength(const StrengthPiece& piece, double offset) const
{
    const PiecePoint p = piece_point(piece, offset);
    return strength_from(p.cohesion, p.factors);
}

// Cohesion changes linearly along a piece and so does the friction angle, which the
// rate-and-state terms raise monotonically; anphi, sqrt_anphi and tan_phi rise with it. Each
// therefore takes its extremes at x and y, and the strength those of their products.
//
// Where the friction angle phi itself is linear, at dphi per unit plastic strain, u =
// sqrt_anphi = tan(pi/4 + phi/2) and w = 1/tan_phi change by u' = dphi (1 + u^2)/2 and w' =
// -dphi (1 + w^2), so that
//   anphi'' = dphi^2 (1 + u^2)(1 + 3u^2)/2,
//   amc''   = (1 + u^2)(2 dcohesion dphi + cohesion dphi^2 u),
//   (cohesion w)'' = (1 + w^2)(2 cohesion dphi^2 w - 2 dcohesion dphi),
// each largest in size at the largest u, w and cohesion. The lookup tables of the GPU build
// interpolate sin and tan linearly, within h^2/8 of sin and h^2 tan (1 + tan^2)/4 of tan for
// a table step h, and anphi, sqrt_anphi and cohesion/tan_phi follow them through their
// derivatives, bounded here twice over.
MatProps::StrengthRange MatProps::piece_strength_range(const StrengthPiece& piece,
                                                       double x, double y) const
{
    StrengthRange range;
    const PiecePoint px = piece_point(piece, x), py = piece_point(piece, y);
    const double c[2] = {px.cohesion, py.cohesion};
    const AngleFactors f[2] = {px.factors, py.factors};
    const double c_lo = std::min(c[0], c[1]), c_hi = std::max(c[0], c[1]);
    const double t_lo = std::min(f[0].tan_phi, f[1].tan_phi);
    const double t_hi = std::max(f[0].tan_phi, f[1].tan_phi);
    const double u_lo = std::min(f[0].sqrt_anphi, f[1].sqrt_anphi);
    const double u_hi = std::max(f[0].sqrt_anphi, f[1].sqrt_anphi);
    range.anphi[0] = std::min(f[0].anphi, f[1].anphi);
    range.anphi[1] = std::max(f[0].anphi, f[1].anphi);
    range.amc[0] = 2 * c_lo * u_lo;
    range.amc[1] = 2 * c_hi * u_hi;
    // As strength_from: cohesion/tan_phi up to tension_max, which zero friction (tan_phi 0) gives.
    range.ten_max[0] = t_hi > 0 ? std::min(tension_max, c_lo / t_hi) : tension_max;
    range.ten_max[1] = t_lo > 0 ? std::min(tension_max, c_hi / t_lo) : tension_max;

    range.curvature_amc = range.curvature_anphi = range.curvature_ten = -1;
    range.error_amc = range.error_anphi = range.error_ten = 0;
    if (piece.rsf == 1 && piece.dfriction != 0) return range;
    const double dphi = (piece.rsf == 2 ? 0 : piece.dfriction) * DEG2RAD;
    const double dc = std::fabs(piece.dcohesion * dphi);
    range.curvature_anphi = 0.5 * dphi * dphi * (1 + u_hi * u_hi) * (1 + 3 * u_hi * u_hi);
    range.curvature_amc = (1 + u_hi * u_hi) * (2 * dc + c_hi * dphi * dphi * u_hi);
    if (t_lo > 0) {
        const double w = 1 / t_lo;
        range.curvature_ten = (1 + w * w) * 2 * (dc + c_hi * dphi * dphi * w);
    }
#ifdef NPROF
    if (piece.rsf != 0) return range;
    const double sin_error = SIN_XDELTA * SIN_XDELTA / 8;
    const double tan_error = TAN_XDELTA * TAN_XDELTA * t_hi * (1 + t_hi * t_hi) / 4;
    // d anphi/d sin = (anphi + 1)^2/2, d sqrt_anphi = d anphi/(2 sqrt_anphi).
    range.error_anphi = (range.anphi[1] + 1) * (range.anphi[1] + 1) * sin_error;
    range.error_amc = 2 * c_hi * range.error_anphi / u_lo;
    if (t_lo > 0) range.error_ten = 2 * c_hi * tan_error / (t_lo * t_lo);
#endif
    return range;
}

void MatProps::update_state_variable(int e, double slip_rate, double& state_variable,
                                     double dt, int state_model) const
{
    const double theta_min = 1e-12;
    const double theta_max = 1e12;

    switch (state_model) {
    case 0:
        // Steady-state model: keep theta fixed.
        break;
    case 1:
        {
            double d = 0.0;
            double n = 0.;
            for (int m = 0; m < nmat; ++m) {
                const double k = material_weight(e, m);
                if (k == 0) continue;
                d += param_at(characteristic_distance, m) * k;
                n += k;
            }
            d = (n > 0) ? (d / n) : 0.0;
            if (d < 1e-12) return;

            const double slip_rate_eff = rsf_slip_rate_eff(slip_rate);
            const double dtheta = (1.0 - (slip_rate_eff * state_variable / d)) * dt;
            if (!std::isfinite(dtheta)) return;

            double new_theta = state_variable + dtheta;
            if (new_theta < theta_min) new_theta = theta_min;
            if (new_theta > theta_max) new_theta = theta_max;
            state_variable = new_theta;
        }
        break;
    case 2:
        {
            if (slip_rate == 0.0 || dt == 0.0) return;

            double d = 0.0;
            double n = 0.;
            for (int m = 0; m < nmat; ++m) {
                const double k = material_weight(e, m);
                if (k == 0) continue;
                d += param_at(characteristic_distance, m) * k;
                n += k;
            }
            d = (n > 0) ? (d / n) : 0.0;
            if (d < 1e-12) return;

            const double theta = std::clamp(state_variable, theta_min, theta_max);
            const double rate = slip_rate / d;
            const double ratio = rate * theta;
            constexpr double min_normal = std::numeric_limits<double>::min();
            constexpr double max_finite = std::numeric_limits<double>::max();
            const bool normal_rate = rate >= min_normal && rate <= max_finite;
            // Keep V fixed during the step. Under the slip law, log(V*theta/Dc)
            // decays exponentially with rate V/Dc (Ruina, 1983).
            double log_ratio, scaled_dt;
            if (normal_rate && ratio >= min_normal && ratio <= max_finite) {
                log_ratio = std::log(ratio);
                scaled_dt = rate * dt;
            } else {
                const double log_rate = std::log(slip_rate) - std::log(d);
                log_ratio = log_rate + std::log(theta);
                scaled_dt = normal_rate ? rate * dt : std::exp(log_rate + std::log(dt));
            }
            const double log_change = std::expm1(-scaled_dt) * log_ratio;
            state_variable = std::clamp(theta * std::exp(log_change), theta_min, theta_max);
        }
        break;
    default:
        break;
    }
}

// The current space and the relaxed structure both limit opening. Elastic
// compression alone cannot erase the irreversible dilation history.
double MatProps::dilation_factor(int e) const
{
    const double ref = phi0(e);
    const double pore = std::max(phi(e), (*plastic_porosity)[e]);
    if (pore <= ref) return 1;
    const double limit = arithmetic_property(critical_state_porosity,e);
    return pore >= limit ? 0 : (limit-pore)/(limit-ref);
}

// Largest plastic volume increment consistent with the relaxed pore limit.
// The linear estimate avoids a logarithm on steps far from crossing it.
double MatProps::dilation_capacity(int e, double trial) const
{
    if (critical_state_porosity.empty() || trial <= 0) return trial;
    const double pore = (*plastic_porosity)[e];
    const double gap = arithmetic_property(critical_state_porosity,e)-pore;
    const double slope = failure_pressure_coeff(e)-pore;
    if (gap <= 0) return 0;
    if (trial*slope <= gap || slope <= gap) return trial;
    return -std::log1p(-gap/slope);
}

MatProps::AngleFactors MatProps::angle_factors(int e, double phi, double psi, bool rsf) const
{
    if (psi < 0 && pore_strain) psi *= compaction_factor(e);
    const double sphi = rsf ? std::sin(phi * DEG2RAD) : sin_safe(sin_table,phi * DEG2RAD);
    double spsi = rsf ? std::sin(psi * DEG2RAD) : sin_safe(sin_table,psi * DEG2RAD);
    if (psi > 0 && !critical_state_porosity.empty())
        spsi = std::min(sphi,spsi*dilation_factor(e));

    AngleFactors factors;
    factors.anphi = (1 + sphi) / (1 - sphi);
    factors.anpsi = (1 + spsi) / (1 - spsi);
    factors.sqrt_anphi = std::sqrt(factors.anphi);
    factors.zero_friction = phi == 0;
    factors.tan_phi = factors.zero_friction ? 0 :
        rsf ? std::tan(phi*DEG2RAD) : tan_safe(tan_table,phi*DEG2RAD);
    return factors;
}

MatProps::Strength MatProps::strength_from(double cohesion, const AngleFactors& factors) const
{
    Strength st;
    st.anphi = factors.anphi;
    st.anpsi = factors.anpsi;
    st.amc = 2 * cohesion * factors.sqrt_anphi;
    st.ten_max = factors.zero_friction ? tension_max : std::min(tension_max, cohesion/factors.tan_phi);
    return st;
}

MatProps::PlasticProps MatProps::plastic_props_rsf(int e, double pls, double slip_rate,
                                                   double& dyn_fric_coeff, double& state_variable,
                                                   double dt, int state_model,
                                                   bool frozen_history) const
{
    if (!frozen_history) update_state_variable(e, slip_rate, state_variable, dt, state_model);
    const Weakening w = plastic_weakening_rsf(e, pls, slip_rate, dyn_fric_coeff, state_variable,
                                              state_model, frozen_history);
    return PlasticProps{strength_from(w.cohesion, angle_factors(e, w.friction, w.dilation, true)), w.hardening};
}

void MatProps::rsf_friction_from_state(int e, double pls, double slip_rate,
                                       double state_variable, double& dyn_fric_coeff,
                                       int state_model) const
{
    plastic_weakening_rsf(e, pls, slip_rate, dyn_fric_coeff, state_variable, state_model);
}


double MatProps::rho(int e) const
{
    const double celsius0 = 273;

    // average temperature of this element
    double T = 0;
    ConstConnAccessor conn = connectivity[e];
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        T += temperature[conn[i]];
    }
    T /= NODES_PER_ELEM;

    double TinCelsius = T - celsius0;
    double result = 0;
    double n = 0.;
    for (int m=0; m<nmat; m++) {
        // TODO: compressibility
        const double weight = material_weight(e, m);
        result += rho0[m] * (1 - expansivity[m] * TinCelsius) * weight;
        n += weight;
    }
    double rho = result / n;   // solid density with thermal expansion
    if (melt_porosity) {
        // Generic compaction flow (McKenzie) mixture density: the melt (fluid) fraction phi displaces
        // solid matrix, so rho_mix = (1-phi)*rho_solid + phi*rho_fluid, with the constant fluid
        // density melt_rho (same value the Darcy buoyancy in compute_darcy_flux uses).
        // NOT gated on compaction_flow alone: a seeded melt blob (ic.has_porosity_blob) must stay
        // buoyant when the Darcy machinery is off -- that is the frozen-in (zero-permeability)
        // limit, the natural single-phase control run for the segregation experiments. Gated on
        // the flag, the blob would be MASSLESS with compaction-flow off (uniform isothermal density -> no flow
        // at all). phi == 0 gives rho unchanged, so melt-free runs are bit-identical either way.
        double phi = (*porosity)[e];
        if (phi < 0.0) phi = 0.0;
        if (phi > 1.0) phi = 1.0;
        rho = (1.0 - phi) * rho + phi * melt_rho;
    }
    return rho;
}


// Effective density for the force/mass/BC balance: see the declaration (matprops.hpp).
double MatProps::rho_eff(int e) const
{
    if (compaction_flow || !has_hydraulic_diffusion) return rho(e);
    return hydraulic_bulk_density(*this, e);
}


double MatProps::alpha(int e) const
{
    return arithmetic_mean(expansivity, elemmarkers[e]);
}


double MatProps::cp(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_CP];
}


double MatProps::k(int e) const
{
    // compaction-flow thermal advection: phi-weighted mixture conductivity (parallel bound). therm_cond is a
    // pure solid property, unlike rho(e), so this one weights it directly. Reduces to the solid
    // value when there is no melt.
    if (compaction_flow) {
        const double phi = (*porosity)[e];
        return (1.0 - phi) * arithmetic_mean(therm_cond, elemmarkers[e]) + phi * fluid_conductivity;
    }
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_K];
}

// Mixture volumetric heat capacity for the thermal mass and the melt-advection speed
// (doc/dev/compaction-flow-thermal.md). Reduces to rho(e)*cp(e) when there is no melt;
// compute_mass consumes it unconditionally.
double MatProps::rhocp_mix(int e) const
{
    if (compaction_flow) {
        const double phi = (*porosity)[e];
        // rho(e) ALREADY returns the phi mixture (1-phi)*rho_s + phi*melt_rho, so multiplying it
        // by (1-phi) again would double-count the porosity. rho(e) - phi*melt_rho IS
        // (1-phi)*rho_s exactly, so this is the documented formula.
        return (rho(e) - phi * melt_rho) * cp(e) + phi * melt_rho * cf_cp_f;
    }
    return vol_heat_capacity(e);
}

// hydraulic parameters
MatProps::PoreFrame MatProps::intact_frame(int e) const
{
    PoreFrame frame;
    double total = 0;
    for (int m = 0; m < nmat; ++m) {
        const double w = material_weight(e,m);
        total += w;
        if (w == 0 || porosity0[m] > 0) continue;
        frame.weight += w;
        frame.plastic += w*failure_pressure_coefficients[m];
        frame.beta += w/bulk_modulus[m];
    }
    if (frame.weight > 0) {
        frame.beta /= frame.weight;
        frame.weight /= total;
        frame.plastic /= total;
    }
    return frame;
}

double MatProps::created_porosity(int e) const
{
    if (!can_open(e)) return 0;
    double pore = 0;
    for (int j = 0; j < NODES_PER_ELEM; ++j)
        pore += (*created_pores)[e*NODES_PER_ELEM+j];
    return pore/NODES_PER_ELEM;
}

double MatProps::existing_porosity(int e) const
{
    if (melt_porosity) return 0;   // the array holds the melt fraction, not a hydraulic porosity
    if (!pore_strain) return (*porosity)[e];
    if (!frames.empty()) return host_state(e,strain_at(e)).phi;
    const double ref = phi0(e);
    return advance_porosity(ref,existing_biot(e),ref,(*pore_strain)[e]);
}

double MatProps::phi(int e) const
{
    return existing_porosity(e) + created_porosity(e);
}

double MatProps::transport_porosity(int e) const
{
    return plastic_transport ? (*plastic_porosity)[e] : phi(e);
}

// Reference porosity of the current material mixture for storage and hydraulic activity.
double MatProps::phi0(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_PHI0];
}

double MatProps::material_permeability(int m, double pore) const
{
    const double k = hydraulic_perm[m];
    if (!hydraulic_permeability_evolves() || !k) return k;
    const double ref = permeability_reference_porosity.empty() ? porosity0[m] : permeability_reference_porosity[m];
    return permeability_evolution_option == 1 ? kozeny_carman(k,ref,pore) :
           k * std::pow(pore/ref,permeability_exponent[m]);
}

double MatProps::perm(int e) const
{
    if (has_opening_material && phi(e) == 0) return 0;
    if (!hydraulic_permeability_evolves()) return harmonic_property(hydraulic_perm,e);
    const double pore = transport_porosity(e);
    if (pore == 0) return 0;
    // The transport porosity belongs to the element. Average resistance
    // at that state, including when constituents have different exponents.
    if (nmat == 1) return material_permeability(0,pore);
    if (!sole_material.empty() && sole_material[e] >= 0) return material_permeability(sole_material[e],pore);
    double total = 0, resistance = 0;
    for (int m = 0; m < nmat; ++m) {
        const double w = material_weight(e,m);
        if (!w) continue;
        const double k = material_permeability(m,pore);
        if (k == 0) return 0;
        resistance += w/k;
        total += w;
    }
    return total/resistance;
}

double MatProps::pore_recovery_rate(int e) const
{
    double t = 0, rate = 0;
    double total = 0.;
    for (int j = 0; j < NODES_PER_ELEM; ++j)
        t += temperature[connectivity[e][j]]/NODES_PER_ELEM;
    if (!(t > 0 && std::isfinite(t))) return std::numeric_limits<double>::quiet_NaN();
    for (int m = 0; m < nmat; ++m) {
        const double weight = material_weight(e,m);
        total += weight;
        if (weight == 0 || pore_recovery_time[m] == 0) continue;
        const double t0 = pore_recovery_temperature[m];
        rate += weight*(t0/t)/pore_recovery_time[m] *
                std::exp(-pore_recovery_energy[m]/gas_constant*(1/t-1/t0));
    }
    return rate/total;
}

double MatProps::matrix_capacity(int e) const
{
    return dual_porosity_storage.empty() ? 0 : arithmetic_property(dual_porosity_storage,e);
}

double MatProps::exchange(int e) const
{
    return dual_porosity_exchange.empty() ? 0 : arithmetic_property(dual_porosity_exchange,e);
}

double MatProps::alpha_solid(int e) const
{
    return arithmetic_property(expansivity, e);
}

double MatProps::alpha_fluid(int e) const
{
    return arithmetic_property(fluid_alpha, e);
}

double MatProps::beta_fluid(int e) const
{
    // Already stored as the compressibility; see refresh_elem_cache().
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_BETA_FLUID];
}

double MatProps::rho_fluid_reference(int e) const
{
    return arithmetic_property(fluid_rho0, e, has_nonporous_material ? &porosity0 : nullptr);
}

double MatProps::rho_fluid_reference(const double_vec &density, const int_vec &marker_counts,
                                    const double_vec *porosity)
{
    return arithmetic_mean(density, marker_counts, porosity);
}

double MatProps::cp_fluid(int e) const
{
    return arithmetic_property(fluid_heat_capacity, e);
}

double MatProps::vol_heat_capacity(int e) const
{
    const double solid = rho(e) * cp(e);
    if (!use_saturated_heat_capacity) return solid;
    const double pore = phi(e);
    if (pore == 0) return solid;
    return (1-pore)*solid + pore*rho_fluid_reference(e)*cp_fluid(e);
}

double MatProps::mu_fluid(int e) const
{
    return arithmetic_property(fluid_visc, e, has_nonporous_material ? &porosity0 : nullptr);
}

double MatProps::alpha_biot(int e) const
{
    if (!can_open(e)) return host_coupling(e);
    return host_coupling(e)+opened_biot(e,created_porosity(e));
}

double MatProps::host_coupling(int e) const
{
    const double a = existing_biot(e);
    if (!finite_density || a == 0) return a;
    if (!frames.empty()) return host_state(e,strain_at(e)).coupling;
    const double ref = phi0(e);
    // The transition strain log(1-(ref/a)^2) is below -(ref/a)^2.
    if (-(*pore_strain)[e]*a*a <= ref*ref) return a;
    return pore_coupling(ref,a,existing_porosity(e));
}

// Scale only the contractive part of shear flow. Existing pores are
// calibrated at their reference coupling. The intact share has no initial
// pore scale, so its compliant fraction comes from the spherical void law.
double MatProps::compaction_factor(int e) const
{
    const auto frame = pore_frame(e);
    const double a = existing_biot(e);
    const double host = a > 0 ? (frames.empty() ? pore_coupling(phi0(e),a,existing_porosity(e))/a :
                                std::min(1.,host_coupling(e)/a)) : 0;
    return (1-frame.weight)*host + opened_biot(e,created_porosity(e));
}

double MatProps::existing_biot(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_ALPHA_BIOT];
}


double MatProps::frame_yield(int e) const
{
    // Off the per-element cache: master's 8 slots are full (MPC_FAILURE_PRESSURE, MPC_PHI0).
    return arithmetic_property(frame_yield_by_mat, e);
}

double MatProps::failure_pressure_coeff(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_FAILURE_PRESSURE];
}

double MatProps::beta_mineral(int e) const
{
    return arithmetic_property(grain_compressibility, e, has_nonporous_material ? &porosity0 : nullptr);
}

// Rate-and-state friction parameters
double MatProps::d_a(int e) const
{
    return arithmetic_property(direct_a, e);
}

double MatProps::e_b(int e) const
{
    return arithmetic_property(evolution_b, e);
}

double MatProps::c_v(int e) const
{
    return arithmetic_property(characteristic_velocity, e);
}

double MatProps::d_c(int e) const
{
    return arithmetic_property(characteristic_distance, e);
}

double MatProps::tau_dl(int e) const
{
    return arithmetic_property(duvaut_lions_time, e);
}
