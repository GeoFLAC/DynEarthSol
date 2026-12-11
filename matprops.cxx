#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "constants.hpp"
#include "utils.hpp"
#include "matprops.hpp"


namespace {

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
    double arithmetic_mean(const double_vec &s, const int_vec &n, const double_vec *porosity = nullptr)
    {
        if (s.size() == 1) return s[0];

        double result = 0;
        int m = 0;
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
    double harmonic_mean(const double_vec &s, const int_vec &n, const double_vec *porosity = nullptr)
    {
        if (s.size() == 1) return s[0];

        double result = 0;
        int m = 0;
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


void initialize_porosity(const Param &param, Variables &var)
{
    if (!var.porosity) {
        const auto &initial = param.ic.porosity;
        if (!param.control.has_hydraulic_diffusion &&
            std::none_of(initial.begin(), initial.end(), [](double phi) { return phi != 0; }))
            return;
        var.porosity = new double_vec;
    }
    #pragma acc wait
    var.porosity->resize(var.nelem);
    for (int e = 0; e < var.nelem; ++e)
        (*var.porosity)[e] = initial_porosity(param.ic, (*var.elemmarkers)[e]);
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

DiffusionShape::DiffusionShape(const double_vec &components) : DiffusionShape()
{
    if (components.empty()) return;
    const int slot[3][3] = {{0,3,4}, {3,1,5}, {4,5,2}};
    for (int i = 0; i < NDIMS; ++i) {
        const int a = (NDIMS == 2 && i == 1) ? 2 : i;
        for (int j = 0; j < NDIMS; ++j) {
            const int b = (NDIMS == 2 && j == 1) ? 2 : j;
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

#ifndef ACC
namespace {
template<std::size_t N> using Vector = std::array<double, N>;
template<std::size_t N> using Matrix = std::array<Vector<N>, N>;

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

constexpr double sqrt2 = 1.4142135623730950488;
constexpr Vector<6> identity = {1, 1, 1, 0, 0, 0};

// Modal projectors on a Kelvin basis (normal, then sqrt(2)-weighted shear).
// The TI stiffness and fluidity use the same material frame.
void ti_operators(const double* axis, const TIStiffness& c, const double* ratios,
                  Matrix<6>& stiffness, Matrix<6>& fluidity)
{
    constexpr int first[] = {0, 1, 2, 0, 0, 1};
    constexpr int second[] = {0, 1, 2, 1, 2, 2};
    Vector<6> axial, plane, axial_dev;
    for (int i = 0; i < 6; ++i) {
        axial[i] = axis[first[i]] * axis[second[i]] * (i < 3 ? 1 : sqrt2);
        plane[i] = identity[i] - axial[i];
        axial_dev[i] = axial[i] - 0.5 * plane[i];
    }
    for (int j = 0; j < 6; ++j) {
        double u[3]{};
        u[first[j]] = axis[second[j]] / (j < 3 ? 1 : sqrt2);
        u[second[j]] = axis[first[j]] / (j < 3 ? 1 : sqrt2);
        for (int d = 0; d < 3; ++d) u[d] -= axial[j] * axis[d];
        for (int i = j; i < 6; ++i) {
            const int a = first[i], b = second[i];
            const double cross = (axis[a] * u[b] + u[a] * axis[b]) * (i < 3 ? 1 : sqrt2);
            const double tangent = double(i == j) - cross - axial[i]*axial[j] - 0.5*plane[i]*plane[j];
            const double extension = axial_dev[i] * axial_dev[j] * (2.0/3.0);
            stiffness[i][j] = stiffness[j][i] =
                (c.a - c.n) * plane[i]*plane[j] + c.c * axial[i]*axial[j] +
                c.f * (plane[i]*axial[j] + axial[i]*plane[j]) + 2*c.l*cross + 2*c.n*tangent;
            fluidity[i][j] = fluidity[j][i] = 0.5 *
                (cross/ratios[0] + tangent/ratios[1] + extension/ratios[2]);
        }
    }
}
} // namespace

void MatProps::initialize_material_tensors(const Param& p)
{
    const Mat& mat = p.mat;
    for (const auto& components : mat.permeability_tensors)
        material_resistance.push_back(diffusion_shape(inverse_spd(diffusion_matrix(DiffusionShape(components)))));
    for (const auto& components : mat.thermal_tensors)
        material_thermal_shapes.emplace_back(components);
    material_ti = (!mat.ti_axes.empty() || mat.ti_viscosity_ratios.size() > 3) &&
                  (!ti_materials.empty() || !mat.ti_viscosity_ratios.empty());
    if (!material_ti) return;
    has_ti_bulk = p.control.has_hydraulic_diffusion && !ti_materials.empty();
    isotropic_dashpot = mat.ti_viscosity_ratios.empty();
    if (!ti_materials.empty()) material_stiffness.resize(nmat);
    if (rheol_type == rh_maxwell) material_fluidity.resize(nmat);
    const double unit_ratios[] = {1, 1, 1};
    for (int m = 0; m < nmat; ++m) {
        Matrix<6> stiffness, fluidity;
        const auto* ratios = isotropic_dashpot ? unit_ratios
            : mat.ti_viscosity_ratios.data() + (mat.ti_viscosity_ratios.size() == 3 ? 0 : 3*m);
        ti_operators(mat.material_ti_axis(m), ti_materials.empty() ? TIStiffness{} : ti_materials[m],
                     ratios, stiffness, fluidity);
        if (!material_stiffness.empty()) material_stiffness[m] = stiffness;
        if (!material_fluidity.empty()) material_fluidity[m] = fluidity;
    }
}

void MatProps::refresh_material_tensors(int nelem)
{
    if (material_ti) {
        elastic_operator.resize(nelem);
        material_stiffness_bound.resize(nelem);
    }
    if (!material_resistance.empty()) permeability_cache.assign(nelem, DiffusionShape());
    if (!material_thermal_shapes.empty()) thermal_cache.assign(nelem, DiffusionShape());
    if (!material_ti && permeability_cache.empty() && thermal_cache.empty()) return;

    #pragma omp parallel for default(none) shared(identity) firstprivate(nelem)
    for (int e = 0; e < nelem; ++e) {
        const auto& counts = elemmarkers[e];
        const int total = std::accumulate(counts.begin(), counts.end(), 0);
        Matrix<6> stiffness{};
        Matrix<NDIMS> resistance{}, conduction{};
        const double k_hyd = permeability_cache.empty() ? 0 : perm(e);
        const double k_th = thermal_cache.empty() ? 0 : k(e);
        for (int m = 0; m < nmat; ++m) {
            const double w = total ? static_cast<double>(counts[m]) / total : double(m == 0);
            if (w == 0) continue;
            if (!material_stiffness.empty()) add_scaled(stiffness, w, material_stiffness[m]);
            if (k_hyd > 0)
                add_scaled(resistance, w * (k_hyd / param_at(hydraulic_perm, m)),
                           diffusion_matrix(material_resistance[m]));
            if (k_th > 0)
                add_scaled(conduction, w * (param_at(therm_cond, m) / k_th),
                           diffusion_matrix(material_thermal_shapes[m]));
        }
        if (k_hyd > 0) permeability_cache[e] = diffusion_shape(inverse_spd(resistance));
        if (k_th > 0) thermal_cache[e] = diffusion_shape(conduction);
        if (!material_ti) continue;

        if (material_stiffness.empty()) {
            Matrix<6> unused;
            const double vertical[] = {0, 0, 1}, unit_ratios[] = {1, 1, 1};
            ti_operators(vertical, ti_stiffness(e), unit_ratios, stiffness, unused);
        }
        material_stiffness_bound[e] = matrix_bound(stiffness);
        elastic_operator[e] = rheol_type == rh_maxwell ? inverse_spd(stiffness) : stiffness;
        if (has_ti_bulk) {
            const auto normal = rheol_type == rh_maxwell
                ? Vector<6>{elastic_operator[e][0][0] + elastic_operator[e][0][1] + elastic_operator[e][0][2],
                            elastic_operator[e][1][0] + elastic_operator[e][1][1] + elastic_operator[e][1][2],
                            elastic_operator[e][2][0] + elastic_operator[e][2][1] + elastic_operator[e][2][2]}
                : solve_cholesky(cholesky(stiffness), identity);
            cache_props[std::size_t(e)*MP_STRIDE + MPC_BULKM] = 1 / (normal[0] + normal[1] + normal[2]);
        }
    }
}
#endif

MatProps::MatProps(const Param& p, const Variables& var) :
  rheol_type(p.mat.rheol_type),
  nmat(p.mat.nmat),
  permeability_shape(p.mat.permeability_tensor),
  thermal_shape(p.mat.thermal_conductivity_tensor),
  has_thermal_tensor(thermal_shape.anisotropic || !p.mat.thermal_tensors.empty()),
  has_partial_saturation(std::any_of(p.mat.pore_saturation_option.begin(), p.mat.pore_saturation_option.end(),
                            [](int m) { return m != saturation_full; })),
  saturation_weighted_storage(has_partial_saturation && p.mat.pore_saturation_storage_option == 1),
  is_plane_strain(p.mat.is_plane_strain),
  visc_min(p.mat.visc_min),
  visc_max(p.mat.visc_max),
  tension_max(p.mat.tension_max),
  therm_diff_max(p.mat.therm_diff_max),
  coord(*var.coord),
  connectivity(*var.connectivity),
  temperature(*var.temperature),
  stress(*var.stress),
  strain_rate(*var.strain_rate),
  elemmarkers(*var.elemmarkers),
  log_table(table_or_empty(var.log_table)),
  tan_table(table_or_empty(var.tan_table)),
  sin_table(table_or_empty(var.sin_table)),
  porosity(var.porosity)
{
    rho0 = p.mat.rho0;
    alpha = p.mat.alpha;
    bulk_modulus = p.mat.bulk_modulus;
    shear_modulus = p.mat.shear_modulus;
    ti_materials = p.mat.ti_stiffness;
    visc_exponent = p.mat.visc_exponent;
    visc_coefficient = p.mat.visc_coefficient;
    visc_activation_energy = p.mat.visc_activation_energy;
    visc_activation_volume = p.mat.visc_activation_volume;
    heat_capacity = p.mat.heat_capacity;
    therm_cond = p.mat.therm_cond;
    pls0 = p.mat.pls0;
    pls1 = p.mat.pls1;
    cohesion0 = p.mat.cohesion0;
    cohesion1 = p.mat.cohesion1;
    friction_angle0 = p.mat.friction_angle0;
    friction_angle1 = p.mat.friction_angle1;
    dilation_angle0 = p.mat.dilation_angle0;
    dilation_angle1 = p.mat.dilation_angle1;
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
    has_nonporous_material = p.control.has_hydraulic_diffusion &&
        std::find(porosity0.begin(), porosity0.end(), 0.0) != porosity0.end();
    hydraulic_perm = p.mat.hydraulic_perm;
    fluid_rho0 = p.mat.fluid_rho0;
    fluid_alpha = p.mat.fluid_alpha;
    fluid_bulk_modulus = p.mat.fluid_bulk_modulus;
    fluid_visc = p.mat.fluid_visc;
    biot_coeff = p.mat.biot_coeff;
    failure_pressure_coefficients = p.mat.failure_pressure_coeff;
    grain_compressibility = p.mat.grain_compressibility;
    // An empty list (a Param not built by the input reader) means saturated.
    for (int m = 0; m < nmat; ++m)
        saturation_laws.push_back(p.mat.pore_saturation_option.empty()
            ? SaturationLaw{saturation_full, 0, 0, 0}
            : SaturationLaw{p.mat.pore_saturation_option[m], p.mat.pore_saturation_alpha[m],
                        p.mat.pore_saturation_n[m], p.mat.pore_saturation_residual[m]});
    // Rate-and-state friction parameters
    direct_a = p.mat.direct_a;
    evolution_b = p.mat.evolution_b;
    characteristic_velocity = p.mat.characteristic_velocity;
    characteristic_distance = p.mat.characteristic_distance;

    // Cache the material-only creep terms with the grouping used by visc(), so the
    // result is bit-identical at opt <= 2.
    {
        // J mol^-1 K^-1, as the Chen & Morgan creep law uses it.
        const double gas_constant = 8.3144;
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

#ifndef ACC
    initialize_material_tensors(p);
#endif
    refresh_elem_cache();
}


/* Rebuild the per-element property means only if elemmarkers moved; they are a pure
 * function of it. Every call site sits right after something that moves elemmarkers;
 * a missed one is silent staleness. */
bool MatProps::refresh_elem_cache()
{
    const int nelem = elemmarkers.size();

    // A size change means a new mesh: nothing about the old contents survives it.
    const bool resized = int(cache_props.size()) != nelem * MP_STRIDE;
    if (resized) {
        cache_props.resize(std::size_t(nelem) * MP_STRIDE);
        cache_markers.assign(std::size_t(nelem) * nmat, -1);
    }

    // Compare while copying. `changed` tracks whether the CONTENT moved: on most steps
    // no marker moves and the whole rebuild below is skipped.
    int changed = resized ? 1 : 0;
#ifndef ACC
    #pragma omp parallel for default(none) firstprivate(nelem) reduction(|:changed)
#endif
    // NO `async`: the host reads `changed` immediately below, and appending async would
    // read the reduction before it lands and silently freeze the means.
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector reduction(|:changed)
    for (int e = 0; e < nelem; ++e) {
        for (int m = 0; m < nmat; ++m) {
            const std::size_t i = std::size_t(e) * nmat + m;
            const int v = elemmarkers[e][m];
            if (cache_markers[i] != v) { cache_markers[i] = v; changed = 1; }
        }
    }
    if (!changed) return false;

#ifndef ACC
    #pragma omp parallel for default(none) firstprivate(nelem)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int e = 0; e < nelem; ++e) {
        double* c = &cache_props[std::size_t(e) * MP_STRIDE];
        c[MPC_BULKM]      = harmonic_mean(bulk_modulus, elemmarkers[e]);
        c[MPC_SHEARM]     = harmonic_mean(shear_modulus, elemmarkers[e]);
        c[MPC_PHI0]      = arithmetic_mean(porosity0, elemmarkers[e]);
        c[MPC_ALPHA_BIOT] = arithmetic_mean(biot_coeff, elemmarkers[e]);
        c[MPC_FAILURE_PRESSURE] = arithmetic_mean(failure_pressure_coefficients, elemmarkers[e]);
        c[MPC_CP]         = arithmetic_mean(heat_capacity, elemmarkers[e]);
        c[MPC_K]          = arithmetic_mean(therm_cond, elemmarkers[e]);
        // Stored as the compressibility, so beta_fluid() is a plain load like the others.
        c[MPC_BETA_FLUID] = 1.0 / harmonic_mean(fluid_bulk_modulus, elemmarkers[e],
            has_nonporous_material ? &porosity0 : nullptr);
    }
    if (!ti_materials.empty()
#ifndef ACC
        && !material_ti
#endif
        ) {
        ti_cache.resize(nelem);
        for (int e = 0; e < nelem; ++e) {
            const auto& counts = elemmarkers[e];
            const int total = std::accumulate(counts.begin(), counts.end(), 0);
            TIStiffness mean{};
            for (int m = 0; m < nmat; ++m) {
                const double w = total ? static_cast<double>(counts[m]) / total
                                       : static_cast<double>(m == 0);
                const auto& t = ti_materials[m];
                mean.a += w * t.a;
                mean.c += w * t.c;
                mean.l += w * t.l;
                mean.n += w * t.n;
                mean.f += w * t.f;
            }
            ti_cache[e] = mean;
        }
    }
#ifndef ACC
    refresh_material_tensors(nelem);
#endif
    return true;
}


MatProps::~MatProps()
{
    #pragma acc exit data delete(rho0,alpha,bulk_modulus,shear_modulus,visc_exponent)
    #pragma acc exit data delete(visc_coefficient,visc_activation_energy,visc_activation_volume)
    #pragma acc exit data delete(heat_capacity,therm_cond,pls0,pls1,cohesion0)
    #pragma acc exit data delete(friction_angle0,friction_angle1,dilation_angle0,dilation_angle1)

    // Deleting hydraulic properties
    #pragma acc exit data delete(porosity0,hydraulic_perm,fluid_rho0,fluid_alpha,fluid_bulk_modulus,fluid_visc,biot_coeff,grain_compressibility,failure_pressure_coefficients)
    // Deleting rate-and-state friction properties
    #pragma acc exit data delete(direct_a,evolution_b,characteristic_velocity,characteristic_distance)
    // #pragma acc exit data delete(static_friction_coefficient)
}


double MatProps::bulkm(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_BULKM];
}


double MatProps::shearm(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_SHEARM];
}

TIStiffness MatProps::ti_stiffness(int e) const
{
    if (!ti_cache.empty()) return ti_cache[e];
    const double g = shearm(e);
    const double lambda = bulkm(e) - 2.0 / 3.0 * g;
    const double normal = lambda + 2 * g;
    return {normal, normal, g, g, lambda};
}

double MatProps::ti_stiffness_bound(int e) const
{
#ifndef ACC
    if (material_ti) return material_stiffness_bound[e];
#endif
    return ti_stiffness(e).upper_bound();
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
    const double pressure = -trace(stress[e]) / NDIMS;

    // strain-rate
    double edot = second_invariant(strain_rate[e]);
    // min strain rate to prevent viscosity -> inf
    edot = std::max(edot, min_strain_rate);
    return {T, pressure, edot};
}

double MatProps::material_visc(int m, CreepState state) const
{
    // Viscosity law from Chen and Morgan (1990, JGR).
    return 0.25 * pow_safe(log_table, state.rate, visc_pow_edot[m]) * visc_coef_term[m]
         * std::exp((visc_activation_energy[m] + visc_activation_volume[m] * state.pressure)
         / (visc_nR[m] * state.temperature)) * 1e6;
}

double MatProps::visc(int e) const
{
    const auto state = creep_state(e);
    double result = 0;
    int n = 0;

    for (int m=0; m<nmat; m++) {
        // Absent materials add 0/visc0 == 0, so the skip is exact, and it keeps
        // visc0 == 0 from contributing a NaN.
        const int marker_count = elemmarkers[e][m];
        if (marker_count == 0) continue;

        result += marker_count / material_visc(m, state);
        n += marker_count;
    }

    double visc = n / result;

    // applying min & max limits
    visc = std::clamp(visc, visc_min, visc_max);

    return visc;
}

#ifndef ACC
std::array<double, 6> MatProps::ti_stress_increment(int e, const std::array<double, 6>& strain,
    const std::array<double, 6>& old, double dt, double pressure_shift, double& viscosity) const
{
    const auto& elastic = elastic_operator[e];
    Vector<6> rhs{};
    if (rheol_type != rh_maxwell) {
        for (int i = 0; i < 6; ++i) {
            rhs[i] = pressure_shift * identity[i];
            for (int j = 0; j < 6; ++j) rhs[i] += elastic[i][j] * strain[j];
        }
        return rhs;
    }

    Matrix<6> fluidity{};
    if (isotropic_dashpot) {
        viscosity = visc(e);
        add_scaled(fluidity, 1 / viscosity, material_fluidity.front());
    } else {
        const auto state = creep_state(e);
        const auto& counts = elemmarkers[e];
        const int total = std::accumulate(counts.begin(), counts.end(), 0);
        double reference = std::numeric_limits<double>::infinity(), weight_sum = 0;
        for (int m = 0; m < nmat; ++m) {
            const double fraction = total ? static_cast<double>(counts[m]) / total : double(m == 0);
            if (fraction == 0) continue;
            const double eta = std::max(material_visc(m, state), std::numeric_limits<double>::denorm_min());
            // Normalize the fluidities relative to the smallest viscosity before
            // applying the limits of the scalar harmonic mixture.
            if (eta < reference) {
                const double rescale = eta / reference;
                weight_sum *= rescale;
                for (auto& row : fluidity)
                    for (double& value : row) value *= rescale;
                reference = eta;
            }
            const double weight = fraction * (eta == reference ? 1 : reference / eta);
            weight_sum += weight;
            add_scaled(fluidity, weight, material_fluidity[m]);
        }
        viscosity = std::clamp(reference / weight_sum, visc_min, visc_max);
        for (auto& row : fluidity)
            for (double& value : row) value = (value / weight_sum) / viscosity;
    }

    // (C^-1 + dt M/2) dS = dE - dt M S_old + C^-1 dP I.
    Matrix<6> system = elastic;
    add_scaled(system, 0.5 * dt, fluidity);
    for (int i = 0; i < 6; ++i) {
        rhs[i] = strain[i];
        for (int j = 0; j < 6; ++j)
            rhs[i] += pressure_shift * elastic[i][j] * identity[j] - dt * fluidity[i][j] * old[j];
    }
    return solve_cholesky(cholesky(system), rhs);
}
#endif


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
    int n = 0;
    for (int m=0; m<nmat; m++) {
        const int k = elemmarkers[e][m];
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
    int n = 0;
    for (int m=0; m<nmat; m++) {
        const int k = elemmarkers[e][m];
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
    return angle_factors(phi, psi, piece.rsf != 0);
}

void MatProps::rsf_terms(int e, double slip_rate, double state_variable, int state_model,
                         double terms[2]) const
{
    double d_a_avg = 0.0;
    double e_b_avg = 0.0;
    double c_v_avg = 0.0;
    double d_c_avg = 0.0;
    int n = 0;
    for (int m = 0; m < nmat; ++m) {
        const int k = elemmarkers[e][m];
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
    if (w.n == 0) {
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
    const double ratio_min = 1e-10;

    switch (state_model) {
    case 0:
        // Steady-state model: keep theta fixed.
        break;
    case 1:
        {
            double d = 0.0;
            int n = 0;
            for (int m = 0; m < nmat; ++m) {
                const int k = elemmarkers[e][m];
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
            double d = 0.0;
            int n = 0;
            for (int m = 0; m < nmat; ++m) {
                const int k = elemmarkers[e][m];
                if (k == 0) continue;
                d += param_at(characteristic_distance, m) * k;
                n += k;
            }
            d = (n > 0) ? (d / n) : 0.0;
            if (d < 1e-12) return;

            double theta = state_variable;
            if (theta < theta_min) theta = theta_min;
            if (theta > theta_max) theta = theta_max;

            const double slip_rate_eff = rsf_slip_rate_eff(slip_rate);
            double ratio = slip_rate_eff * theta / d;
            if (ratio < ratio_min) ratio = ratio_min;

            const double dtheta = -ratio * std::log(ratio) * dt;
            if (std::isfinite(dtheta)) {
                double new_theta = theta + dtheta;
                if (!std::isfinite(new_theta) || new_theta <= 0.0) {
                    state_variable = d / slip_rate_eff;
                } else {
                    if (new_theta < theta_min) new_theta = theta_min;
                    if (new_theta > theta_max) new_theta = theta_max;
                    state_variable = new_theta;
                }
            } else {
                state_variable = d / slip_rate_eff;
            }
        }
        break;
    default:
        break;
    }
}

MatProps::Strength MatProps::derived_strength(double cohesion, double phi, double psi,
                                              bool rsf) const
{
    return strength_from(cohesion, angle_factors(phi, psi, rsf));
}

MatProps::AngleFactors MatProps::angle_factors(double phi, double psi, bool rsf) const
{
    const double sphi = rsf ? std::sin(phi * DEG2RAD) : sin_safe(sin_table,phi * DEG2RAD);
    const double spsi = rsf ? std::sin(psi * DEG2RAD) : sin_safe(sin_table,psi * DEG2RAD);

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
    return PlasticProps{derived_strength(w.cohesion, w.friction, w.dilation, true), w.hardening};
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
    int n = 0;
    for (int m=0; m<nmat; m++) {
        // TODO: compressibility
        result += rho0[m] * (1 - alpha[m] * TinCelsius) * elemmarkers[e][m];
        n += elemmarkers[e][m];
    }
    double rho = result / n;
    return rho;
}


double MatProps::cp(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_CP];
}


double MatProps::k(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_K];
}

// hydraulic parameters
double MatProps::phi(int e) const
{
    return porosity ? (*porosity)[e] : 0;
}

// Reference porosity of the current material mixture for storage and hydraulic activity.
double MatProps::phi0(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_PHI0];
}

double MatProps::perm(int e) const
{
    return harmonic_mean(hydraulic_perm, elemmarkers[e]);
}

double MatProps::alpha_fluid(int e) const
{
    return arithmetic_mean(fluid_alpha, elemmarkers[e]);
}

double MatProps::beta_fluid(int e) const
{
    // Already stored as the compressibility; see refresh_elem_cache().
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_BETA_FLUID];
}

double MatProps::rho_fluid_reference(int e) const
{
    return rho_fluid_reference(fluid_rho0, elemmarkers[e], has_nonporous_material ? &porosity0 : nullptr);
}

double MatProps::rho_fluid_reference(const double_vec &density, const int_vec &marker_counts,
                                    const double_vec *porosity)
{
    return arithmetic_mean(density, marker_counts, porosity);
}

double MatProps::mu_fluid(int e) const
{
    return arithmetic_mean(fluid_visc, elemmarkers[e], has_nonporous_material ? &porosity0 : nullptr);
}

double MatProps::alpha_biot(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_ALPHA_BIOT];
}

double MatProps::failure_pressure_coeff(int e) const
{
    return cache_props[std::size_t(e) * MP_STRIDE + MPC_FAILURE_PRESSURE];
}

double MatProps::beta_mineral(int e) const
{
    return arithmetic_mean(grain_compressibility, elemmarkers[e], has_nonporous_material ? &porosity0 : nullptr);
}

// Rate-and-state friction parameters
double MatProps::d_a(int e) const
{
    return arithmetic_mean(direct_a, elemmarkers[e]);
}

double MatProps::e_b(int e) const
{
    return arithmetic_mean(evolution_b, elemmarkers[e]);
}

double MatProps::c_v(int e) const
{
    return arithmetic_mean(characteristic_velocity, elemmarkers[e]);
}

double MatProps::d_c(int e) const
{
    return arithmetic_mean(characteristic_distance, elemmarkers[e]);
}
