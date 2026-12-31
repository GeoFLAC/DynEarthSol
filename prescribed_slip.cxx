#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <vector>

#include "constants.hpp"
#include "parameters.hpp"
#include "binaryio.hpp"
#include "matprops.hpp"
#include "field_table.hpp"
#include "prescribed_slip.hpp"
#include "utils.hpp"
#ifdef USEMPI
#include "mpi_simulation.hpp"
#endif

namespace {

bool finite_positive(double value)
{
    return value > 0 && std::isfinite(value);
}


double patch_area(double length, double width)
{
#ifdef THREED
    return length * width;
#else
    (void) length;
    return width;  // per unit length out of the plane
#endif
}


[[noreturn]] void invalid_slip_patch(std::size_t patch, const char* reason)
{
    die_error(EXIT_CONFIG_VALUE, "prescribed slip patch ", patch, ' ', reason, ".");
}


// Moment (N m) of moment magnitude mw, Hanks and Kanamori (1979) as in earthquake_state.cxx
double moment_of_magnitude(double mw)
{
    return portable::pow(10.0, 1.5 * mw + 9.1);
}


// slip_option 2: the patch a magnitude and a mechanism imply, centered on the hypocenter,
// or lowered down dip until its top edge reaches z = 0 if it would rise above it
SlipPatch scaled_patch(const Source& src)
{
    SlipPatch p;
    p.strike = src.patch_strike;
    p.dip = src.patch_dip;
    p.rake = src.patch_rake;
    scaling_relation_size(src.scaling_relation_option, src.magnitude, p.rake, p.length, p.width);
    p.slip = 0;
    p.moment = moment_of_magnitude(src.magnitude);
    if (!std::isfinite(p.length) || !std::isfinite(p.width) || !std::isfinite(p.moment))
        die(EXIT_CONFIG_VALUE, "slip_source.magnitude gives a nonfinite patch size or moment.");
    for (int d=0; d<NDIMS; ++d)
        p.center[d] = src.hypocenter[d];

    const double rise = p.center[NDIMS-1] + 0.5 * p.width * portable::sin(p.dip * DEG2RAD);
    if (rise > 0) {
        double strike_dir_3d[3], dip_dir_3d[3], fault_normal_3d[3], slip_dir_3d[3];
        slip_patch_frame(p.strike, p.dip, p.rake, strike_dir_3d, dip_dir_3d, fault_normal_3d, slip_dir_3d);
        const double shift = rise / portable::sin(p.dip * DEG2RAD);  // along down dip
#ifdef THREED
        for (int d=0; d<NDIMS; ++d) p.center[d] += shift * dip_dir_3d[d];
#else
        p.center[0] += shift * dip_dir_3d[0];
        p.center[1] += shift * dip_dir_3d[2];
#endif
    }
    return p;
}


std::vector<SlipPatch> single_slip_patch(const Source& src)
{
    if (src.slip_option == 1) {
        SlipPatch p;
        for (int d=0; d<NDIMS; ++d)
            p.center[d] = src.patch_center[d];
        p.strike = src.patch_strike;
        p.dip = src.patch_dip;
        p.rake = src.patch_rake;
        p.length = src.patch_length;
        p.width = src.patch_width;
        p.slip = src.patch_slip;
        p.moment = 0;
        return {p};
    }
    return {scaled_patch(src)};
}

constexpr const char* source_size_field = "prescribed slip source size";
constexpr const char* source_field = "prescribed slip source";
constexpr const char* band_field = "prescribed slip eigenstrain";

// Compare source values in cfg units before using a checkpointed band.
// Parsed subfault values are independent of table paths and formatting.
double_vec checkpoint_source(const Param& param)
{
    const Source& src = param.source;
    if (!src.slip_option) return {};
    double_vec values{static_cast<double>(src.slip_option), src.slip_start_time_in_yr,
                      src.slip_duration_in_yr, src.band_halfwidth, param.mesh.resolution};
    if (src.slip_option == 3) {
        constexpr int values_per_patch = NDIMS == 3 ? NDIMS + 6 : NDIMS + 5;
        values.reserve(values.size() + src.subfaults.size() * values_per_patch);
        for (const SlipPatch& patch : src.subfaults) {
            values.insert(values.end(), patch.center, patch.center + NDIMS);
            values.insert(values.end(), {patch.strike, patch.dip, patch.rake, patch.slip, patch.width});
#ifdef THREED
            values.push_back(patch.length);
#endif
        }
    } else {
        values.insert(values.end(), {src.patch_strike, src.patch_dip, src.patch_rake});
        if (src.slip_option == 1) {
            values.insert(values.end(), src.patch_center.begin(), src.patch_center.end());
            values.insert(values.end(), {src.patch_slip, src.patch_width});
#ifdef THREED
            values.push_back(src.patch_length);
#endif
        } else {
            values.insert(values.end(), src.hypocenter.begin(), src.hypocenter.end());
            values.insert(values.end(), {src.magnitude, static_cast<double>(src.scaling_relation_option)});
        }
    }
    return values;
}



// (east, north, up) -> model components; 2D keeps east and up
void to_model(const double v3[3], double v[NDIMS])
{
#ifdef THREED
    for (int d=0; d<NDIMS; ++d) v[d] = v3[d];
#else
    v[0] = v3[0];
    v[1] = v3[2];
#endif
}


// sym(a (x) b) in the storage order of tensor_t
void sym_outer(const double a[NDIMS], const double b[NDIMS], double t[NSTR])
{
#ifdef THREED
    t[0] = a[0]*b[0];
    t[1] = a[1]*b[1];
    t[2] = a[2]*b[2];
    t[3] = 0.5 * (a[0]*b[1] + a[1]*b[0]);
    t[4] = 0.5 * (a[0]*b[2] + a[2]*b[0]);
    t[5] = 0.5 * (a[1]*b[2] + a[2]*b[1]);
#else
    t[0] = a[0]*b[0];
    t[1] = a[1]*b[1];
    t[2] = 0.5 * (a[0]*b[1] + a[1]*b[0]);
#endif
}


// Integrate the symmetric eigenstrain norm with the rigidity-weighted band volume.
double band_moment(const double t[NSTR], double mu_volume)
{
    double norm = 0;
    for (int i=0; i<NSTR; ++i) {
        const double weighted = t[i] * mu_volume;
        norm = portable::hypot(norm, weighted);
        if (i >= NDIMS) norm = portable::hypot(norm, weighted);
    }
    return std::sqrt(2.0) * norm;
}


double dot(const double a[NDIMS], const double b[NDIMS])
{
    double s = 0;
    for (int d=0; d<NDIMS; ++d) s += a[d]*b[d];
    return s;
}


void build_slip_eigenstrain(const Param& param, Variables& var)
{
    const Source& src = param.source;
    const auto single = src.slip_option == 3 ? std::vector<SlipPatch>{} : single_slip_patch(src);
    const auto& patches = src.slip_option == 3 ? src.subfaults : single;
    const double halfwidth = param.source.band_halfwidth * param.mesh.resolution;
    const bool report_each = patches.size() <= 10;

    var.slip_eigenstrain = new tensor_t(var.nelem, 0);
    tensor_t& eigenstrain = *var.slip_eigenstrain;
    std::vector<char> in_band(var.nelem);

    array_t centroid(var.nelem);
    for (int e=0; e<var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double c[NDIMS] = {0};
        for (int k=0; k<NODES_PER_ELEM; ++k)
            for (int i=0; i<NDIMS; ++i)
                c[i] += (*var.coord)[conn[k]][i] / NODES_PER_ELEM;
        for (int i=0; i<NDIMS; ++i) centroid[e][i] = c[i];
    }

    const std::ios::fmtflags flags = std::cout.flags();
    const std::streamsize precision = std::cout.precision();
    std::cout << "  Prescribed slip: eigenstrain band of half-width " << halfwidth
              << " m on " << patches.size() << " patch(es), " << var.nelem << " elements\n";

    double total_moment = 0;
    double overlap_bound = 0;
    for (std::size_t p=0; p<patches.size(); ++p) {
        const SlipPatch& patch = patches[p];
        const double area = patch_area(patch.length, patch.width);
        if (!finite_positive(area))
            invalid_slip_patch(p, "requires a finite, positive area");
        double strike_dir_3d[3], dip_dir_3d[3], fault_normal_3d[3], slip_dir_3d[3];
        slip_patch_frame(patch.strike, patch.dip, patch.rake,
                         strike_dir_3d, dip_dir_3d, fault_normal_3d, slip_dir_3d);

        double strike_dir[NDIMS], dip_dir[NDIMS], fault_normal[NDIMS], slip_dir[NDIMS];
        to_model(strike_dir_3d, strike_dir);
        to_model(dip_dir_3d, dip_dir);
        to_model(fault_normal_3d, fault_normal);
        to_model(slip_dir_3d, slip_dir);

        // Select the band and integrate its rigidity in the same pass.
        int count = 0;
        double band_volume = 0, shear_modulus_integral = 0;
        for (int e=0; e<var.nelem; ++e) {
            double offset[NDIMS];
            for (int i=0; i<NDIMS; ++i) offset[i] = centroid[e][i] - patch.center[i];

            bool inside = std::fabs(dot(offset, dip_dir)) <= 0.5 * patch.width &&
                          std::fabs(dot(offset, fault_normal)) <= halfwidth;
#ifdef THREED
            inside = inside && std::fabs(dot(offset, strike_dir)) <= 0.5 * patch.length;
#endif
            in_band[e] = inside;
            if (inside) {
                ++count;
                band_volume += (*var.volume)[e];
                shear_modulus_integral += var.mat->shearm(e) * (*var.volume)[e];
            }
        }
        if (count == 0) {
            die_error(EXIT_CONFIG_VALUE, "prescribed slip patch ", p,
                      " contains no element centroid; ",
                      "widen slip_source.band_halfwidth or check the patch position.");
        }
        if (!finite_positive(band_volume) || !finite_positive(shear_modulus_integral))
            invalid_slip_patch(p, "requires a finite, positive band volume and rigidity");
        const double mean_shear_modulus = shear_modulus_integral / band_volume;
        if (!finite_positive(mean_shear_modulus))
            invalid_slip_patch(p, "requires a finite, positive mean rigidity");

        // The prescribed moment fixes slip through the mean rigidity of this band.
        const double slip = patch.moment > 0
            ? patch.moment / (mean_shear_modulus * patch.length * patch.width) : patch.slip;
        if (!finite_positive(slip))
            invalid_slip_patch(p, "requires finite, positive slip");
        const double potency = area * slip;
        if (!finite_positive(potency))
            invalid_slip_patch(p, "requires a finite, positive slip potency");
        const double moment = mean_shear_modulus * potency;
        if (!finite_positive(moment))
            invalid_slip_patch(p, "requires a finite, positive moment");
        total_moment += moment;
        if (!std::isfinite(total_moment))
            invalid_slip_patch(p, "makes the total moment nonfinite");

        // Potency per unit band volume multiplies the unit shear tensor.
        const double scale = area / band_volume;
        double patch_strain[NSTR];
        if (std::isnormal(scale) && std::isnormal(slip)) {
            double slip_vector[NDIMS];
            for (int i=0; i<NDIMS; ++i) slip_vector[i] = slip * slip_dir[i];
            sym_outer(slip_vector, fault_normal, patch_strain);
            for (int i=0; i<NSTR; ++i) patch_strain[i] *= scale;
        } else {
            // Combine exponents before rounding each component. Both the
            // area ratio and the potency density can exceed the scalar range.
            int potency_exp, volume_exp;
            const double potency_fraction = std::frexp(potency, &potency_exp);
            const double volume_fraction = std::frexp(band_volume, &volume_exp);
            const double density_fraction = potency_fraction / volume_fraction;
            sym_outer(slip_dir, fault_normal, patch_strain);
            for (int i=0; i<NSTR; ++i) {
                int component_exp;
                const double component = std::frexp(patch_strain[i], &component_exp);
                patch_strain[i] = std::scalbn(component * density_fraction,
                                              component_exp + potency_exp - volume_exp);
            }
        }
        double max_component = 0;
        for (int i=0; i<NSTR; ++i) {
            if (!std::isfinite(patch_strain[i]))
                invalid_slip_patch(p, "gives nonfinite eigenstrain");
            max_component = std::max(max_component, std::abs(patch_strain[i]));
        }
        if (max_component == 0)
            invalid_slip_patch(p, "gives zero eigenstrain after normalization");

        // Overlapping patches add their strain tensors in input order.
        overlap_bound += max_component;
        for (int e=0; e<var.nelem; ++e) {
            if (!in_band[e]) continue;
            for (int i=0; i<NSTR; ++i)
                eigenstrain[e][i] += patch_strain[i];
        }

        if (report_each) {
            std::cout << std::scientific << std::setprecision(4)
                      << "    patch " << p << ": " << count << " elements, effective width "
                      << band_volume / area << " m, mean shear modulus " << mean_shear_modulus << " Pa";
            if (patch.moment > 0)
                std::cout << ", length " << patch.length << " m, width " << patch.width
                          << " m, slip " << slip << " m";
            std::cout << ", M0 " << moment << (NDIMS == 3 ? " N m" : " N m/m")
                      << " (band sum " << band_moment(patch_strain, shear_modulus_integral) << ")";
#ifdef THREED
            std::cout << std::fixed << std::setprecision(2)
                      << ", Mw " << (2.0 / 3.0) * (portable::log10(moment) - 9.1);
#endif
            std::cout << '\n';
        }
    }
    // The component bound avoids scanning the mesh for ordinary patch sums.
    if (!std::isfinite(overlap_bound)) {
        for (int e=0; e<var.nelem; ++e)
            for (int i=0; i<NSTR; ++i)
                if (!std::isfinite(eigenstrain[e][i]))
                    die(EXIT_CONFIG_VALUE, "Overlapping prescribed slip patches give nonfinite eigenstrain.");
    }
    std::cout << std::scientific << std::setprecision(4)
              << "    total M0 " << total_moment << (NDIMS == 3 ? " N m" : " N m/m");
#ifdef THREED
    std::cout << std::fixed << std::setprecision(2)
              << ", Mw " << (2.0 / 3.0) * (portable::log10(total_moment) - 9.1);
#endif
    std::cout << '\n';
    std::cout.flags(flags);
    std::cout.precision(precision);
}

} // namespace


bool representable_slip_potency(double length, double width, double slip)
{
    const double area = patch_area(length, width);
    return finite_positive(area) && finite_positive(area * slip);
}


std::vector<SlipPatch> read_subfault_table(const std::string& filename)
{
    std::ifstream f(filename);
    if (! f) {
        die_error(EXIT_IO_OPEN, "cannot open slip_source.subfault_filename '", filename, "'.");
    }

    std::vector<SlipPatch> patches;
    std::string line;
    for (int lineno=1; std::getline(f, line); ++lineno) {
        const std::size_t hash = line.find('#');
        if (hash != std::string::npos) line.erase(hash);
        std::istringstream s(line);
        if ((s >> std::ws).eof()) continue;
        double v[9];
        int n = 0;
        while (n < 9 && (s >> v[n]) && std::isfinite(v[n])) ++n;
        if (n != 9 || !(s >> std::ws).eof()) {
            die_error(EXIT_CONFIG_DATA, filename, ":", lineno, " must list 9 finite numbers ",
                      "'x y z strike dip rake slip length width'.");
        }

        SlipPatch p;
#ifdef THREED
        p.center[0] = v[0];  p.center[1] = v[1];  p.center[2] = v[2];
#else
        p.center[0] = v[0];  p.center[1] = v[2];
#endif
        p.strike = v[3];
        p.dip = v[4];
        p.rake = v[5];
        p.slip = v[6];
        p.length = v[7];
        p.width = v[8];
        p.moment = 0;

        if (!(p.dip > 0 && p.dip <= 90) || !(p.width > 0) || p.slip < 0
#ifdef THREED
            || !(p.length > 0)
#endif
            ) {
            die_error(EXIT_CONFIG_DATA, filename, ":", lineno, ": dip must be in (0, 90], ",
                      "slip >= 0, and length and width > 0.");
        }
        if (p.slip > 0 && !representable_slip_potency(p.length, p.width, p.slip)) {
            die_error(EXIT_CONFIG_DATA, filename, ":", lineno,
                      " must give a finite, positive area and slip potency.");
        }
#ifndef THREED
        if (!slip_patch_is_in_plane(p.strike, p.dip, p.rake)) {
            die_error(EXIT_CONFIG_DATA, filename, ":", lineno, ": in 2D the strike must be 0 ",
                      "or 180 and the rake 90 or -90 (in-plane dip slip).");
        }
#endif
        if (p.slip > 0) patches.push_back(p);
    }
    if (patches.empty()) {
        die_error(EXIT_CONFIG_DATA, "slip_source.subfault_filename '", filename,
                  "' has no patch with slip.");
    }
    return patches;
}


void scaling_relation_size(int option, double mw, double rake, double& length, double& width)
{
    // Wells and Coppersmith (1994), table 2A: log10(km) = a + b Mw, for the subsurface
    // rupture length (RLD) and the down-dip rupture width (RW). Rake classes as theirs:
    // within 45 degrees of horizontal is strike slip, otherwise reverse (up) or normal.
    (void) option;  // only option 1 so far; input.cxx validates it
    const double s = portable::sin(rake * DEG2RAD);
    double a_len, b_len, a_wid, b_wid;
    if (std::fabs(s) < portable::sin(45 * DEG2RAD)) {
        a_len = -2.57; b_len = 0.62; a_wid = -0.76; b_wid = 0.27;  // strike slip
    }
    else if (s > 0) {
        a_len = -2.42; b_len = 0.58; a_wid = -1.61; b_wid = 0.41;  // reverse
    }
    else {
        a_len = -1.88; b_len = 0.50; a_wid = -1.14; b_wid = 0.35;  // normal
    }
    length = 1e3 * portable::pow(10.0, a_len + b_len * mw);
    width = 1e3 * portable::pow(10.0, a_wid + b_wid * mw);
}


void slip_patch_frame(double strike, double dip, double rake,
                      double along_strike[3], double down_dip[3],
                      double normal[3], double slip_dir[3])
{
    const double phi = strike * DEG2RAD;
    const double delta = dip * DEG2RAD;
    const double lambda = rake * DEG2RAD;

    along_strike[0] = portable::sin(phi);
    along_strike[1] = portable::cos(phi);
    along_strike[2] = 0;

    down_dip[0] = portable::cos(delta) * portable::cos(phi);
    down_dip[1] = -portable::cos(delta) * portable::sin(phi);
    down_dip[2] = -portable::sin(delta);

    normal[0] = portable::sin(delta) * portable::cos(phi);
    normal[1] = -portable::sin(delta) * portable::sin(phi);
    normal[2] = portable::cos(delta);

    // rake 90 (thrust) moves the hanging wall up dip
    for (int i=0; i<3; ++i)
        slip_dir[i] = portable::cos(lambda) * along_strike[i] - portable::sin(lambda) * down_dip[i];
}

#ifndef THREED
bool slip_patch_is_in_plane(double strike, double dip, double rake)
{
    // Both the patch normal and the slip direction must fit the east-up plane.
    constexpr double tolerance = 1e-9;
    double along_strike[3], down_dip[3], normal[3], slip_direction[3];
    slip_patch_frame(strike, dip, rake, along_strike, down_dip, normal, slip_direction);
    return std::fabs(normal[1]) <= tolerance && std::fabs(slip_direction[1]) <= tolerance;
}
#endif


double slip_ramp_fraction(const Param& param, double time)
{
    const double elapsed = time - param.source.slip_start_time;
    if (elapsed <= 0) return 0;
    // The absolute end time can round down by a significant part of a short ramp.
    if (elapsed >= param.source.slip_duration) return 1;
    return elapsed / param.source.slip_duration;
}


void write_prescribed_slip_checkpoint(const Param& param, const Variables& var, HDF5Output& output)
{
    if (!param.source.slip_option) return;
    const double fraction = slip_ramp_fraction(param, var.time);
    const bool active = 0 < fraction && fraction < 1;
    if (!active && !var.slip_eigenstrain) return;

    // An active ramp may have no band just after remeshing. A band from the final
    // increment can persist until the next step, but must never seed another source.
    const double_vec source = active ? checkpoint_source(param) : double_vec{};
    if (source.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        die(EXIT_RUNTIME_RESOURCE, "Prescribed slip source is too large to checkpoint.");
    output.write_scalar(static_cast<int>(source.size()), source_size_field);
    if (active) output.write_aux_array(source, source_field);
    if (var.slip_eigenstrain)
        output.write_cell_array(*var.slip_eigenstrain, band_field);
}


void read_prescribed_slip_checkpoint(const Param& param, Variables& var, HDF5Input& input)
{
    const bool has_band = input.has_array(band_field);
    if (input.has_array(source_size_field)) {
        int size;
        input.read_scalar(size, source_size_field);
        if (size == 0) return;

        constexpr const char* mismatch = "Cannot change the prescribed slip source during an active ramp; "
                                         "restore the checkpoint's source inputs.";
        const double_vec expected = checkpoint_source(param);
        if (size < 0 || static_cast<std::size_t>(size) != expected.size())
            die(EXIT_IO_RESTART, mismatch);
        double_vec stored(expected.size());
        input.read_array(stored, source_field);
        if (stored != expected) die(EXIT_IO_RESTART, mismatch);
    } else if (has_band && param.source.slip_option) {
        const double fraction = slip_ramp_fraction(param, var.time);
        if (fraction == 0 || fraction == 1) return;
        std::cerr << "Warning: checkpoint has a prescribed slip band without its source inputs; "
                     "continue with the original source settings.\n";
    }
    if (has_band && param.source.slip_option) {
        var.slip_eigenstrain = new tensor_t(var.nelem);
        input.read_array(*var.slip_eigenstrain, band_field);
        const double* values = var.slip_eigenstrain->data();
        const int count = var.slip_eigenstrain->num_elements();
        if (count > 0 && !std::all_of(values, values + count, [](double value) { return std::isfinite(value); }))
            die(EXIT_IO_RESTART, "Checkpoint contains nonfinite prescribed slip eigenstrain.");
    }
}


void prepare_prescribed_slip(const Param& param, Variables& var, double step_start_time)
{
    MARK_CALL(var);
    const double before = slip_ramp_fraction(param, step_start_time);
    var.slip_step_increment = slip_ramp_fraction(param, var.time) - before;
    const bool applies = var.slip_step_increment > 0;
    const bool build = applies && !var.slip_eigenstrain;
    const bool done = !applies && var.slip_eigenstrain && before == 1.0;
    if (!build && !done) return;
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::PrescribedSlip, var, build)) return;
#endif
    update_prescribed_slip_band(param, var, build);
}

void update_prescribed_slip_band(const Param& param, Variables& var, bool build)
{
    if (build) {
        build_slip_eigenstrain(param, var);
        return;
    }
    #pragma acc wait
    delete var.slip_eigenstrain;
    var.slip_eigenstrain = nullptr;
}
