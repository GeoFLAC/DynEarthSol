#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>   // For realpath, std::free
#include <cstring>
#include <initializer_list>
#include <iostream>
#include <iterator>
#include <optional>
#include <random>    // For std::random_device
#include <set>
#include <sstream>
#include <utility>   // For std::declval
#include <sys/stat.h>
#include <unistd.h>

#include "constants.hpp"
#include "parameters.hpp"
#include "bc.hpp"
#include "binaryio.hpp"
#include "earthquake_state.hpp"
#include "field_table.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "markerset.hpp"
#include "matprops.hpp"
#include "hydraulics.hpp"
#include "output.hpp"
#include "prescribed_slip.hpp"
#include "mpi_simulation.hpp"
#include "monitor.hpp"
#include "point_sources.hpp"
#include "utils.hpp"
#include "mesh.hpp"
#include "3x3-C/dsyevh3.h"

namespace {

// Where a model's files are: its directory resolved (".", "..", symlinks) plus the file prefix,
// the name as given if the directory does not resolve. A prefix differing only in case differs.
std::string model_location(const std::string& modelname)
{
    const std::size_t slash = modelname.rfind('/');
    const bool bare = (slash == std::string::npos);
    char *dir = realpath(bare ? "." : modelname.substr(0, slash + 1).c_str(), nullptr);
    if (dir == nullptr) return modelname;
    const std::string location = std::string(dir) + "/" + modelname.substr(bare ? 0 : slash + 1);
    std::free(dir);
    return location;
}

// Points fixed in the material (monitor points, point sources) under "<prefix> point ...": their
// count, positions when given, containing elements and barycentric weights; nothing for no points.
// restart() reads them back.
void write_material_points(HDF5Output &bin, const std::string &prefix, const int_vec &elements,
                           const double_vec &weights, const double_vec *positions = nullptr)
{
    if (elements.empty()) return;
    bin.write_scalar(int(elements.size()), prefix + " point count");
    if (positions)
        bin.write_aux_array(*positions, (prefix + " point positions").c_str());
    bin.write_aux_array(elements, (prefix + " point elements").c_str());
    bin.write_aux_array(weights, (prefix + " point weights").c_str());
}

}

void create_output_directory(const std::string& modelname)
{
    const std::size_t slash = modelname.rfind('/');
    const std::string dir = slash == std::string::npos ? "./" : modelname.substr(0, slash + 1);
    int error = 0;
    for (std::size_t i = dir.find('/', 1); i != std::string::npos; i = dir.find('/', i + 1))
        if (mkdir(dir.substr(0, i).c_str(), 0777) != 0 && errno != EEXIST) error = errno;
    if (access(dir.c_str(), W_OK | X_OK) != 0)
        die_error(EXIT_IO_OPEN, "cannot create or write to the directory '", dir,
                  "' of sim.modelname: ", std::strerror(error ? error : errno), ".");
}

Output::Output(const Param& param, const RunRecords& records, const BuildInfo& build, const CpuInfo& cpu,
               const DeviceInfo& dev, int64_t start_time,
               int start_frame) :
    modelname(param.sim.modelname),
    param_(param),
    records_(records),
    restart_from(param.sim.is_restarting
                 ? param.sim.restarting_from_modelname + ":"
                   + std::to_string(param.sim.restarting_from_frame)
                 : std::string("no")),
    build(build),
    cpu(cpu),
    dev(dev),
    peak_rss_gib(0),
    start_time(start_time),
    average_interval(param.mesh.quality_check_step_interval),
    has_marker_output(param.sim.has_marker_output),
    hdf5_compression_level(param.sim.hdf5_compression_level),
    // Only a first frame that overwrites the parent frame the restart read is backed up.
    may_overwrite_(param.sim.is_restarting
        && model_location(param.sim.modelname)
           == model_location(param.sim.restarting_from_modelname)),
    start_frame_(start_frame),
    frame(start_frame),
    last_frame_step_(-1),
    window_opened_(false),
    awaits_window_(false),
    time0(0),
    held_step_(-1)
{}


Output::~Output()
{}


double Output::update_peak_rss_gib()
{
    sample_rss_gib(peak_rss_gib);
    return peak_rss_gib;
}


void Output::write_info(const Variables& var, double dt)
{
    char buffer[256];
    std::snprintf(buffer, 255, "%6d\t%10d\t%12.6e\t%12.4e\t%12.6e\t%8d\t%8d\t%8d\n",
                  frame, var.steps, var.time, dt, run_time_ns*1e-9,
                  var.nnode, var.nelem, var.nseg);

    std::string filename(modelname + ".info");

    // On the first output of a restart, back up the old .info and rewrite
    // it with only the rows for frames before start_frame_, so there are no
    // duplicate or stale entries when the new frame row is appended.
    if (param_.sim.is_restarting && frame == start_frame_) {
        std::vector<std::string> kept_lines;
        if (std::FILE *r = std::fopen(filename.c_str(), "r")) {
            char line[256];
            while (std::fgets(line, sizeof(line), r)) {
                int f_col;
                if (std::sscanf(line, "%d", &f_col) == 1 && f_col < start_frame_)
                    kept_lines.push_back(line);
            }
            std::fclose(r);
        }
        rename_to_old_backup(filename.c_str());
        if (std::FILE *w = std::fopen(filename.c_str(), "w")) {
            for (const auto& line : kept_lines)
                std::fputs(line.c_str(), w);
            const bool failed = std::ferror(w) != 0;
            if (std::fclose(w) != 0 || failed) die_error(EXIT_IO_RW, "Writing '", filename, "' failed.");
        }
    }

    std::FILE* f;
    if (frame == 0)
        f = std::fopen(filename.c_str(), "w");
    else
        f = std::fopen(filename.c_str(), "a");

    if (f == nullptr) {
        die_error(EXIT_IO_OPEN, "cannot open file '", filename, "' for writing");
    }

    if (std::fputs(buffer, f) == EOF) {
        die_error(EXIT_IO_RW, "failed writing to file '", filename, "'\n\tbuffer written:\n", buffer);
    }

    // The row is smaller than the buffer, so a full disk shows only here.
    if (std::fclose(f) != 0) die_error(EXIT_IO_RW, "Writing '", filename, "' failed.");
}


namespace {

// s1 and s3 of one element: the most compressive and the most tensile principal vector of
// the deviatoric stress, each scaled by its principal value.
template <typename T>
void principal_stress(T s, double s1[NDIMS], double s3[NDIMS])
{
#ifdef THREED
    // Decompose the deviator: under a large mean stress the solver loses the directions.
    const double mean = trace(s) / NDIMS;
    double a[NDIMS][NDIMS], v[NDIMS][NDIMS], w[NDIMS];
    a[0][0] = s[0] - mean;  a[1][1] = s[1] - mean;  a[2][2] = s[2] - mean;
    a[0][1] = s[3];  a[0][2] = s[4];  a[1][2] = s[5];
    dsyevh3(a, v, w);
    const int lo = std::min_element(w, w+NDIMS) - w;
    const int hi = std::max_element(w, w+NDIMS) - w;
    for (int d = 0; d < NDIMS; ++d) {
        s1[d] = w[lo] * v[d][lo];
        s3[d] = w[hi] * v[d][hi];
    }
#else
    const double mag = second_invariant(s);
    const double theta = 0.5 * portable::atan2(2*s[2], s[0] - s[1]);
    // Tension-positive, z up: theta is the angle from +x toward +z of the most tensile axis,
    // which s3 takes; s1 is at a right angle. Shear with sxz > 0 stretches along (1, 1).
    s1[0] = mag * portable::sin(theta);  s1[1] = -mag * portable::cos(theta);
    s3[0] = mag * portable::cos(theta);  s3[1] = mag * portable::sin(theta);
#endif
}

// The conductive heat flux of each element, -k grad(T).
void write_heat_flux(HDF5Output& bin, const Variables& var)
{
    Array2D<double,NDIMS> flux(var.nelem);
    for (int e = 0; e < var.nelem; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];
        double shp[NDIMS][NODES_PER_ELEM];
#ifdef THREED
        get_local_shape_fn(var, e, shp[0], shp[1], shp[2]);
#else
        get_local_shape_fn(var, e, shp[0], shp[1]);
#endif
        const double k = var.mat->k(e);
        for (int d = 0; d < NDIMS; ++d) {
            double gradient = 0;
            for (int i = 0; i < NODES_PER_ELEM; ++i) gradient += shp[d][i] * (*var.temperature)[conn[i]];
            flux[e][d] = -k * gradient;
        }
    }
    bin.write_cell_vec_array(flux, "heat flux");
}

// The Darcy volume flux of each element at the frame's pressure and temperature. One value per
// element: the P1 pressure gradient, and so the flux, is constant there.
void write_darcy_flux(HDF5Output& bin, const Param& param, const Variables& var)
{
    Array2D<double,NDIMS> flux(var.nelem);
    #pragma omp parallel for default(none) shared(param, var, flux)
    for (int e = 0; e < var.nelem; ++e) {
        double q[NDIMS];
        hydraulic_element_flux(param, var, e, q);
        for (int d = 0; d < NDIMS; ++d) flux[e][d] = q[d];
    }
    bin.write_cell_vec_array(flux, "darcy flux");
}

// The groups of fields that sim.derived_fields lists. strain_rate and stress are the tensors
// the frame holds; averaged: they are the frame's "... averaged" arrays. A field that is one
// column of a frame array is a virtual dataset of that column.
void write_derived_fields(HDF5Output& bin, const Param& param, const Variables& var,
                          const tensor_t& strain_rate, const tensor_t& stress, bool averaged)
{
    const unsigned selected = param.sim.derived_fields;

    if (selected & derived_initial_position) {
        for (int d = 0; d < NDIMS; ++d)
            bin.write_column_alias("coord0", NDIMS, d,
                                   d == NDIMS-1 ? "horizon" : d == 0 ? "location_x" : "location_y",
                                   var.nnode, false);
    }

    const auto first = [](const tensor_t& t) {
        double_vec a(t.size());
        for (std::size_t e = 0; e < a.size(); ++e) a[e] = trace(t[e]) / NDIMS;
        return a;
    };
    const auto second = [](const tensor_t& t) {
        double_vec a(t.size());
        for (std::size_t e = 0; e < a.size(); ++e) a[e] = second_invariant(t[e]);
        return a;
    };

    if (strain_rate.size() != std::size_t(var.nelem) || stress.size() != std::size_t(var.nelem))
        die(EXIT_INTERNAL_ASSERT, "The frame's strain rate or stress is not one row per element.");

    if (selected & derived_invariants) {
        bin.write_cell_array(first(*var.strain), "strain I");
        bin.write_cell_array(second(*var.strain), "strain II");
        // 2vtk.py's value; keeps the logarithm and the viscosity finite at zero strain rate.
        const double tiny_strain_rate = 1e-45;
        const double_vec rate = second(strain_rate), tau = second(stress);
        double_vec a(rate.size());
        for (std::size_t e = 0; e < a.size(); ++e) a[e] = portable::log10(rate[e] + tiny_strain_rate);
        bin.write_cell_array(a, "strain-rate II log10");
        bin.write_cell_array(first(stress), "stress I");
        bin.write_cell_array(tau, "stress II");
        for (std::size_t e = 0; e < a.size(); ++e) a[e] = tau[e] / (rate[e] + tiny_strain_rate);
        bin.write_cell_array(a, "effective viscosity");
    }

    if (selected & derived_tensor_components) {
#ifdef THREED
        const char* const component_names[NSTR] = {"XX", "YY", "ZZ", "XY", "XZ", "YZ"};
#else
        const char* const component_names[NSTR] = {"XX", "ZZ", "XZ"};
#endif
        const auto components = [&bin, &component_names](const char* src, const std::string& name,
                                                         std::size_t len) {
            for (int c = 0; c < NSTR; ++c)
                bin.write_column_alias(src, NSTR, c, (name + ' ' + component_names[c]).c_str(), len,
                                       true);
        };
        components("strain", "strain", var.strain->size());
        components(averaged ? "strain-rate averaged" : "strain-rate", "strain-rate",
                   strain_rate.size());
        components(averaged ? "stress averaged" : "stress", "stress", stress.size());
    }

    if (selected & derived_principal_stress) {
        Array2D<double,NDIMS> s1(stress.size()), s3(stress.size());
        for (std::size_t e = 0; e < std::size_t(stress.size()); ++e) {
            double a[NDIMS], b[NDIMS];
            principal_stress(stress[e], a, b);
            for (int d = 0; d < NDIMS; ++d) { s1[e][d] = a[d]; s3[e][d] = b[d]; }
        }
        bin.write_cell_vec_array(s1, "s1");
        bin.write_cell_vec_array(s3, "s3");
    }

    if (selected & derived_heat_flux) write_heat_flux(bin, var);
    if (selected & derived_darcy_flux) write_darcy_flux(bin, param, var);
    if (selected & derived_reference_pressure) {
        // Below the frame's own surface, at its own centroids.
        double_vec ref(var.nelem);
        update_ref_pressure_e(param, var, ref);
        bin.write_cell_array(ref, "reference pressure");
    }
    if ((selected & derived_volume_drift) && var.volume_ref) {
        double_vec drift(var.nelem), penalty(var.nelem);
        for (int e = 0; e < var.nelem; ++e) {
            drift[e] = volume_drift(var, e);
            penalty[e] = volume_drift_stress(var, e);
        }
        bin.write_cell_array(drift, "volume drift");
        bin.write_cell_array(penalty, "volume drift stress");
    }
}

// A number drawn for one frame write, never from the run's state: every frame holds it, and so
// does its marker file, so a restart takes only the marker file written with the frame, also
// against another run of the same mesh and step. A user may edit the marker properties before a
// restart.
// std::random_device reads the system's entropy source in libstdc++ and libc++.
std::uint64_t new_frame_id()
{
    std::random_device device;
    return (std::uint64_t(device()) << 32) | device();
}

bool has_side_profiles(const Variables& var)
{
    return std::any_of(var.side_profile, var.side_profile + NSIDEWALL,
                       [](const SideProfile& p) { return p.nnode() > 0 || p.wall_shift != 0.; });
}

} // anonymous namespace

namespace field_table {
namespace {

struct Row {
    const char *name;
    Kind kind;
    bool (*held)(const Param& param, const Variables& var);
    const char *held_text, *datasets;
};

#define OTHER_ROW(name, kind, held, datasets) \
    {name, kind, [](const Param& param, const Variables& var) -> bool { return held; }, #held, datasets},
// sizeof stops a row that names no member.
#define MEMBER_ROW(name, ...) \
    OTHER_ROW((static_cast<void>(sizeof(std::declval<Variables&>().name)), #name), __VA_ARGS__)

template <class... Args>
[[noreturn]] void stop(const Args&... args)
{
    die_error(EXIT_INTERNAL_ASSERT, args..., " See Messages in doc/field-table.md.");
}

template <class Array>
void check_length(const Param& param, const Variables& var, const Row& row, const Array *array, std::size_t n)
{
    if (row.held(param, var) && array->size() != n)
        stop("The remesh left ", array->size(), " values in ", row.name, " for ", n, " of the new mesh.");
}

constexpr Row member_rows[] = {MEMBER_FIELDS(MEMBER_ROW)};   // indexed by FIELD()
constexpr Row other_rows[] = {OTHER_DATA(OTHER_ROW)};

// The table's own rule: a field needed to continue is saved or a known gap.
template <std::size_t N>
constexpr bool every_state_is_restored(const Row (&rows)[N])
{
    for (const Row& row : rows)
        if (row.kind.role == STATE && !row.kind.where && row.kind.restart != LOST &&
            row.kind.at_frame != WINDOW) return false;
    return true;
}
static_assert(every_state_is_restored(member_rows) && every_state_is_restored(other_rows),
              "a state() row of field_table.hpp is neither saved nor a known gap");

// Calls f(name, required, prefix) for each dataset of a row. prefix: name starts the names of
// several datasets.
template <class F>
void for_each_dataset(const Row& row, F f)
{
    std::istringstream list(row.datasets);
    for (std::string name; std::getline(list >> std::ws, name, ','); ) {
        const bool some_frames = name.back() == '?', prefix = name.back() == '*';
        if (some_frames || prefix) name.pop_back();
        f(name, !some_frames && !prefix, prefix);
    }
}

} // anonymous namespace
} // namespace field_table


namespace {

// The names of the bits set in flags, from the lowest.
template <std::size_t N>
std::string flag_names(unsigned flags, const char* const (&names)[N])
{
    std::string set;
    for (std::size_t i = 0; i < N; ++i)
        if (flags & (1u << i)) set += (set.empty() ? "" : ", ") + std::string(names[i]);
    return set.empty() ? "-" : set;
}

const char* const cadences[] = {"init", "remesh", "event", "check", "slow", "step", "frame",
                                "isostasy", "new dt", "surface"};

} // anonymous namespace


// Whether the check build can compare a field: numbers, and arrays of numbers.
template <class T> struct is_summable : std::is_arithmetic<T> {};
template <class T> struct is_summable<T*> : is_summable<typename std::remove_const<T>::type> {};
template <class T> struct is_summable<std::vector<T>> : is_summable<T> {};
template <class T, int N> struct is_summable<Array2D<T,N>> : is_summable<T> {};
template <> struct is_summable<MatProps> : std::true_type {};

template <class T> static std::uint64_t sum_of(const T& field)
{
    field_table::Checksum checksum;
    if constexpr (is_summable<T>::value) checksum.add(field);
    return checksum.sum;
}

template <class T, std::size_t N> static std::uint64_t sum_of(const T (&fields)[N])
{
    field_table::Checksum checksum;
    if constexpr (is_summable<T>::value) for (const T& field : fields) checksum.add(field);
    return checksum.sum;
}

static std::uint64_t sum_of(const std::vector<MarkerSet*>& markersets)
{
    field_table::Checksum checksum;
    for (const MarkerSet *markers : markersets)
        for (int m = 0; m < markers->get_nmarkers(); ++m) {
            checksum.add(markers->get_id(m));
            checksum.add(markers->get_elem(m));
            checksum.add(markers->get_mattype(m));
            for (int k = 0; k < NODES_PER_ELEM; ++k) checksum.add(markers->get_eta(m)[k]);
        }
    return checksum.sum;
}

static std::uint64_t sum_of(const SideProfile (&profiles)[NSIDEWALL])
{
    field_table::Checksum checksum;
    for (const SideProfile& profile : profiles) {
        checksum.add(profile.node_reldepth);
        checksum.add(profile.wall_shift);
        checksum.add(profile.top_rise);
    }
    return checksum.sum;
}

static std::uint64_t sum_of(EarthquakeState *const& earthquake)
{
    field_table::Checksum checksum;
    if (earthquake) {
        checksum.add(earthquake->in_earthquake_mode);
        checksum.add(earthquake->last_output_step);
        checksum.add(earthquake->cumulative_moment_by_mat);
    }
    return checksum.sum;
}

static std::uint64_t sum_of(GoSPLCoupling *const& coupling)
{
    field_table::Checksum checksum;
    if (coupling) {
        checksum.add(coupling->steps);
        checksum.add(coupling->years);
        checksum.add(coupling->surface);
        checksum.add(coupling->remeshes);
    }
    return checksum.sum;
}

static std::uint64_t sum_of(VirtualTopology *const& grid)
{
    field_table::Checksum checksum;
    if (grid) {
        int_vec ints;
        double_vec doubles;
        grid->serialize(ints, doubles);
        checksum.add(ints);
        checksum.add(doubles);
    }
    return checksum.sum;
}

// Gives each change since the last look to the call that runs, whose name the field's row must hold.
static void look_at_fields(const Variables& var)
{
    using namespace field_table;
    FieldWatch& watch = *var.field_watch;
    if (!watch.on) return;
    #pragma acc wait
    const char *call = watch.call ? watch.call : "main";
    int i = 0;
#define LOOK(name, ...) { \
        const Kind& kind = member_kinds[i]; \
        if (kind.role != SCRATCH && kind.role != UNUSED) { \
            const std::uint64_t sum = sum_of(var.name); \
            if (sum != watch.sums[i] && !holds_name(kind.calls, call) && !computes(call, kind)) \
                stop(watch.call ? call : "The time loop", watch.call ? "()" : "", " changes " #name " in step ", var.steps, \
                     ", but the row of " #name " does not name ", call, "."); \
            watch.sums[i] = sum; \
        } \
    } ++i;
    MEMBER_FIELDS(LOOK)
#undef LOOK
}

// Whether a field or a call with this cadence can come in a step. For WRITE, ask after the step's frame.
static bool is_step_of(unsigned cadence, const Param& param, const Variables& var, int step)
{
    using namespace field_table;
    return (cadence & STEP) ||
        ((cadence & SLOW) && step % slow_updates_interval == 0) ||
        ((cadence & CHECK) && step % param.mesh.quality_check_step_interval == 0) ||
        ((cadence & SURFACE) && param.control.has_moving_mesh &&
         (param.control.surface_process_option != 0 || param.mesh.is_restoring_bottom_every_step)) ||
        ((cadence & NEW_DT) && can_choose_dt(param, var, step)) ||
        ((cadence & WRITE) && var.output->last_frame_step() == step);
}

// Whether the check of the steps can see a field: in a distributed run, root holds its own fields and a
// few others.
static bool is_seen(const Variables& var, int field)
{
    using namespace field_table;
    const Role role = member_kinds[field].role;
    return role != SCRATCH && role != UNUSED &&
        (holds_input(var, field) || (field >= rank_zero_begin && field < rank_zero_end));
}

// When the check of the steps looks.
enum class Look { STEP_ENDS, FRAME, REMESH_STARTS, REMESH_ENDS };

// Stops if a field changed in a step that is not one of its row's. A field rests from the end of a step
// that can change it to the start of the next such step, a remesh or a frame, and must then have the
// same checksum. So every step is checked, and most cost nothing. In a remesh, a KEPT field rests
// whose row does not say REMESH; after it, each field that the rest of the step cannot change.
static void check_steps(Look look, const Param& param, const Variables& var)
{
    using namespace field_table;
    FieldWatch& watch = *var.field_watch;
    if ((look == Look::FRAME || look == Look::REMESH_STARTS) && !watch.in_step) return;
    const int step = var.steps;
    const auto check = [&](int i, const char *name, const auto& field) {
        const unsigned cadence = member_kinds[i].cadence;
        int& since = watch.rest_step[i];
        const bool can_change_now = is_step_of(cadence, param, var, step);
        if (look == Look::REMESH_ENDS) {
            if (since >= 0 && sum_of(field) != watch.rest[i])
                stop("The remesh changes ", name, ", but its row does not say REMESH.");
            const bool rests = !can_change_now && !(cadence & WRITE);
            since = rests ? step - 1 : -1;
            if (rests) watch.rest[i] = sum_of(field);
            return;
        }
        if (!(cadence & STEP)) {
            const bool can_change_next = look == Look::STEP_ENDS && is_step_of(cadence, param, var, step + 1);
            if (since >= 0 && !can_change_now) {
                // Only the end of the step tells whether it writes a frame.
                const bool is_time = cadence & WRITE ? look != Look::FRAME : look != Look::STEP_ENDS || can_change_next;
                if (is_time && sum_of(field) != watch.rest[i])
                    stop(name, " changed in step ", since + 1 == step ? "" : std::to_string(since + 1) + " to ", step,
                         ", but its row lets it change only at: ", flag_names(cadence, cadences), ".");
                if (is_time) since = look == Look::STEP_ENDS ? step : step - 1;
            } else if (look == Look::STEP_ENDS) {
                since = can_change_next ? -1 : step;
                if (!can_change_next) watch.rest[i] = sum_of(field);
            }
        }
        if (look == Look::REMESH_STARTS) {
            const bool rests = member_kinds[i].at_remesh == KEPT && !(cadence & REMESH);
            since = rests ? step : -1;
            if (rests) watch.rest[i] = sum_of(field);
        }
    };
    #pragma acc wait
    int i = 0;
#define CHECK_STEPS(name, ...) if (is_seen(var, i)) check(i, #name, var.name); ++i;
    MEMBER_FIELDS(CHECK_STEPS)
#undef CHECK_STEPS
}

// Looks at each call take time, so a run does so in six steps at most: the first three, the first slow
// one, the first with a mesh check and the one after it, perhaps on a new mesh. Not in a remesh, which
// changes most fields, nor in a distributed run, in whose steps root does not hold the fields.
static void watch_calls(field_table::Cadence cadence, const Param& param, const Variables& var)
{
    using namespace field_table;
    FieldWatch& watch = *var.field_watch;
    look_at_fields(var);
    const int step = var.steps + 1;     // mark_due() comes before the count
    const int since_check = step - param.mesh.quality_check_step_interval;
    watch.on = cadence == STEP && holds_input(var, FIELD(coord)) &&
        (step <= 3 || step == slow_updates_interval || since_check == 0 || since_check == 1);
    if (!watch.on) return;
    #pragma acc wait
    watch.sums.clear();
#define SUM(name, ...) watch.sums.push_back(sum_of(var.name));
    MEMBER_FIELDS(SUM)
#undef SUM
}


// The derived fields of an input that changed since they were computed are stale. The mark names the
// first such input: 2 + its row of INPUTS.
static void compare_inputs(const Param& param, const Variables& var)
{
    using namespace field_table;
    #pragma acc wait
    int row = 0;
#define COMPARE(input_field, derived_fields, when) \
    if ((when) && holds_input(var, input_rows[row].input)) { \
        const std::uint64_t sum = input_sum(var, row); \
        const FieldList& derived = input_rows[row].derived; \
        for (int k = 0; k < derived.count; ++k) { \
            int& mark = (*var.stale_fields)[derived.field[k]]; \
            if ((*var.input_sums)[row*FieldList::max_count + k] != sum && mark < 2) mark = 2 + row; \
        } \
    } \
    ++row;
    INPUTS(COMPARE)
#undef COMPARE
}


// Stops if a derived field is out of date, unless that is a known gap.
static void check_derived(const Param& param, const Variables& var, const char *before, const char *after)
{
    using namespace field_table;
    compare_inputs(param, var);
    for (int i = 0; i < member_count; ++i) {
        const int mark = (*var.stale_fields)[i];
        if (!mark || !member_rows[i].held(param, var) || is_known_gap(param, i)) continue;
        const std::string cause = mark < 2 ? std::string() :
            std::string(": its input ") + member_names[input_rows[mark-2].input] + " changed";
        stop(before, member_names[i], after, ", at step ", var.steps, cause, ".");
    }
}


void create_marks(Variables& var)
{
    if (!field_table::field_check) return;
    var.field_watch = new FieldWatch;
    var.field_watch->look = look_at_fields;
    var.field_watch->rest.resize(field_table::member_count);
    var.field_watch->rest_step.assign(field_table::member_count, -1);
    var.stale_fields = new int_vec(field_table::mark_count, 0);
    var.input_sums = new std::vector<std::uint64_t>(field_table::input_count*field_table::FieldList::max_count, 0);
}


void mark_due(field_table::Cadence cadence, const Param& param, const Variables& var)
{
    using namespace field_table;
    if (!field_check) return;
    FieldWatch& watch = *var.field_watch;
    if (cadence == STEP || cadence == REMESH) {
        if (watch.in_step) check_calls(var, "The step skipped ");   // first: it names the cause
        check_steps(cadence == STEP ? Look::STEP_ENDS : Look::REMESH_STARTS, param, var);
        watch_calls(cadence, param, var);
        if (watch.in_step) check_derived(param, var, "The step left ", " out of date");
        watch.in_step = cadence == STEP;
    }
    if (cadence == ISOSTASY) check_derived(param, var, "The isostasy adjustment left ", " out of date");

    // The cadences of UPDATE_CALLS that begin now.
    const unsigned now = cadence == STEP && is_step_of(SLOW, param, var, var.steps + 1) ? STEP|SLOW : cadence;
    // A function may run in a step if a row says so, or if no row of a step applies to this run.
    char applies[call_count] = {}, runs[call_count] = {}, has_step[call_count] = {};
    int row = 0;
#define IF_DUE(name, call_cadence, when) { \
        constexpr int first = position(call_names, #name); \
        const bool is_wanted = when; \
        if (((call_cadence) & now) && is_wanted) mark_stale(var, {member_count + row}); \
        if ((call_cadence) & (STEP|SLOW|EVENT)) { \
            has_step[first] = 1; \
            applies[first] |= is_wanted; \
            runs[first] |= is_wanted && ((call_cadence) & (now|EVENT)); \
        } \
    } ++row;
    UPDATE_CALLS(IF_DUE)
#undef IF_DUE
    watch.may_run.resize(call_count);
    for (int i = 0; i < call_count; ++i) watch.may_run[i] = has_step[i] && (runs[i] || !applies[i]);
}


void check_calls(const Variables& var, const char *where)
{
    using namespace field_table;
    if (!field_check) return;
    for (int i = member_count; i < mark_count; ++i)
        if ((*var.stale_fields)[i])
            stop(where, call_names[i - member_count], "(), at step ", var.steps, ".");
}


template <class T> static bool is_null(const T&) { return false; }
template <class T> static bool is_null(T *const& array) { return !array; }

void check_allocated(const Param& param, const Variables& var)
{
    using namespace field_table;
    if (!field_check) return;
    // Not KEPT: some of those are null in a valid run, such as regattr after a restart.
#define ALLOCATED(name, ...) \
    if (member_kinds[FIELD(name)].at_remesh != KEPT && member_rows[FIELD(name)].held(param, var) && \
        is_null(var.name)) stop(#name, " is not allocated.");
    MEMBER_FIELDS(ALLOCATED)
#undef ALLOCATED
}


void Output::check_frame(const Variables& var, const std::set<std::string>& names,
                         const std::set<std::string>& checkpoint_names)
{
    using namespace field_table;
    std::set<std::string> unlisted = names;
    const auto check_datasets = [&](const Row& row) {
        const unsigned where = row.kind.where;
        if (!where || !row.held(param_, var)) return;
        for_each_dataset(row, [&](const std::string& name, bool required, bool prefix) {
            if (required && !names.count(name))
                stop("Output: the frame lacks '", name, "', which field_table.hpp lists for ", row.name,
                     " (held when ", row.held_text, ").");
            // A row of several places does not say which dataset is where.
            if ((where == FRAME || where == CHKPT) && names.count(name) &&
                (where == CHKPT) != (checkpoint_names.count(name) > 0))
                stop("Output: '", name, "' is ", where == CHKPT ? "outside" : "in", " the frame's "
                     "/Checkpoint group, but field_table.hpp says ", where == CHKPT ? "CHKPT" : "FRAME", ".");
            if (!prefix) unlisted.erase(name);
            else for (auto it = unlisted.lower_bound(name);
                      it != unlisted.end() && it->compare(0, name.size(), name) == 0; )
                it = unlisted.erase(it);
        });
    };
    for (const Row& row : member_rows) check_datasets(row);
    for (const Row& row : other_rows) check_datasets(row);
    if (!unlisted.empty())
        stop("Output: the frame holds '", *unlisted.begin(), "', which field_table.hpp does not list "
             "for this run.");

    check_calls(var, "Output: before this frame, the run skipped ");   // first: it names the cause
    check_steps(Look::FRAME, param_, var);
    const char *effect = " can be out of date, and a restart from this frame rebuilds it";
    check_derived(param_, var, "Output: ", effect);
    warned_gaps_.resize(member_count, 0);
    for (int i = 0; i < member_count; ++i) {      // those left are known gaps
        if (!(*var.stale_fields)[i] || !member_rows[i].held(param_, var) || warned_gaps_[i]) continue;
        std::cerr << "Warning: " << member_names[i] << effect << ", at step " << var.steps
                  << " (known gap; further frames do not warn).\n";
        warned_gaps_[i] = 1;
    }
}


void check_remesh(const Param& param, const Variables& var)
{
    using namespace field_table;
    if (!field_check) return;
    check_calls(var, "The remesh skipped ");
    check_steps(Look::REMESH_ENDS, param, var);
    compare_inputs(param, var);
    for (int i = 0; i < member_count; ++i)
        if ((*var.stale_fields)[i] && member_rows[i].held(param, var))
            stop(is_carried(member_kinds[i].at_remesh) ? "The remesh did not carry " : "The remesh did not rebuild ",
                 member_names[i], ".");
    check_allocated(param, var);

    const std::size_t nn = var.nnode, ne = var.nelem;
#define LENGTH(name, n) check_length(param, var, member_rows[FIELD(name)], var.name, n);
#define PER_NODE(name, ...) LENGTH(name, nn)
#define PER_ELEMENT(name, ...) LENGTH(name, ne)
#define PER_CORNER(name, ...) LENGTH(name, ne*NODES_PER_ELEM)
    MPI_NODE_VECTORS(PER_NODE) MPI_NODE_ARRAYS(PER_NODE)
    MPI_ELEMENT_VECTORS(PER_ELEMENT) MPI_ELEMENT_ARRAYS(PER_ELEMENT)
    MPI_ELEMENT_CORNERS(PER_CORNER) MPI_IMMUTABLE_ELEMENT_TABLES(PER_ELEMENT)
    PER_NODE(bcflag) PER_NODE(vel_highpass_mean) PER_NODE(surfinfo.dhacc)
    PER_NODE(surfinfo.total_dx) PER_NODE(surfinfo.total_slope) PER_NODE(ntmp)
    PER_ELEMENT(connectivity) PER_ELEMENT(ref_pressure_e) PER_ELEMENT(elemmarkers)
    PER_ELEMENT(markers_in_elem) PER_ELEMENT(etmp) PER_ELEMENT(etmp_int) PER_ELEMENT(tmp_result)
#undef PER_CORNER
#undef PER_ELEMENT
#undef PER_NODE
#undef LENGTH
}


void check_restart(const Param& param, const Variables& var, HDF5Input& bin,
                   const HDF5Input& markers)
{
    using namespace field_table;
    // Every build warns if the run will not continue as before.
    const auto warn = [&](const Row& row) {
        if (row.kind.restart == LOST && row.held(param, var))
            std::cerr << "Warning: the restart does not restore " << row.name << " (known gap).\n";
    };
    for (const Row& row : member_rows) warn(row);
    for (const Row& row : other_rows) warn(row);
    if (!field_check) return;

    std::set<std::string> unread;
    bin.add_names(unread);
    markers.add_names(unread);
    for (auto it = unread.begin(); it != unread.end(); )
        it = bin.was_read(*it) || markers.was_read(*it) ? unread.erase(it) : std::next(it);
    const auto check = [&](const Row& row) {
        if (row.kind.restart != READ || !row.held(param, var)) return;
        for_each_dataset(row, [&](const std::string& name, bool, bool prefix) {
            const auto it = unread.lower_bound(name);
            if (it != unread.end() && (prefix ? it->compare(0, name.size(), name) == 0 : *it == name))
                stop("The restart did not read '", *it, "', which field_table.hpp lists for ",
                     row.name, ".");
        });
    };
    for (const Row& row : member_rows) check(row);
    for (const Row& row : other_rows) check(row);
    compare_inputs(param, var);
    for (int i = 0; i < member_count; ++i)
        if ((*var.stale_fields)[i] && member_rows[i].held(param, var))
            stop("The restart did not rebuild ", member_names[i], ".");
    // A saved and rebuilt field. max_vbc_val is not here: a restart can change the speed.
    if (bin.has_array("bcflag")) {
        int_vec saved(var.nnode);
        bin.read_array(saved, "bcflag");
        if (!std::equal(saved.begin(), saved.end(), var.bcflag->begin(),
                        [](int a, uint b) { return static_cast<uint>(a) == b; }))
            stop("The restart rebuilt bcflag to another value than 'bcflag' of the frame.");
    }
}


namespace {

// The condition of a row, without the names of the structs.
std::string condition(std::string text)
{
    if (text == "ALWAYS" || text == "true") return "always";
    if (text == "false") return "when another function makes it due";
    for (const char *name : {"param.", "var.", "MatProps::"})
        for (std::size_t at; (at = text.find(name)) != std::string::npos; )
            text.erase(at, std::strlen(name));
    for (std::size_t at = 0; (at = text.find('|', at)) != std::string::npos; at += 2)
        text.insert(at, 1, '\\');   // a bare | ends a markdown cell
    return text;
}

// The members whose rows name a call.
std::string changed_by(const char *call)
{
    std::string fields;
    for (int i = 0; i < field_table::member_count; ++i)
        if (field_table::holds_name(field_table::member_kinds[i].calls, call))
            fields += (fields.empty() ? "" : ", ") + std::string(field_table::member_names[i]);
    return fields.empty() ? "-" : fields;
}

void print_section(std::ostream& out, const char *title, std::initializer_list<field_table::Row> rows)
{
    static const char* const roles[] = {"state", "derived", "output", "scratch", "unused"};
    static const char* const places[] = {"frame", "checkpoint", "markers"};
    static const char* const values[] = {"-", "current", "lag", "pending", "window", "known gap"};
    static const char* const transfers[] = {"kept", "meshed", "nearest", "linear", "integral",
                                            "recovered", "relocated", "rebuilt", "reset"};
    static_assert(std::size(roles) == field_table::UNUSED + 1 &&
                  1u << (std::size(cadences) - 1) == field_table::SURFACE &&
                  1u << (std::size(places) - 1) == field_table::MARKER &&
                  std::size(values) == field_table::GAP + 1 &&
                  std::size(transfers) == field_table::RESET + 1, "one name per enumerator");

    out << "\n## " << title << "\n\n"
           "| field | role | can change at | changed by | saved in | restart | in the frame | at a remesh | held when | datasets |\n"
           "|---|---|---|---|---|---|---|---|---|---|\n";
    for (const field_table::Row& row : rows) {
        const field_table::Kind& kind = row.kind;
        out << "| " << row.name << " | " << roles[kind.role]
            << " | " << flag_names(kind.cadence, cadences) << " | " << (*kind.calls ? kind.calls : "-")
            << " | " << flag_names(kind.where, places) << " | " << kind.restart << " | " << values[kind.at_frame] << " | " << transfers[kind.at_remesh]
            << " | " << condition(row.held_text)
            << " | " << (*row.datasets ? row.datasets : "-") << " |\n";
    }
}

} // anonymous namespace


void print_field_table(std::ostream& out)
{
    using namespace field_table;
    out << "The fields of a run and the functions that it must call, from field_table.hpp.\n\n"
           "- role: state is needed to continue the run, derived is rebuilt from the state, output is\n"
           "  for the user, scratch holds nothing between its uses, and no code reads an unused field.\n"
           "- can change at: step, any step; slow, every " << slow_updates_interval << " steps; check, each step with a mesh\n"
           "  check; frame, each step that writes one; new dt, each step that chooses a new dt; surface, each\n"
           "  step of a run with a surface process or a bottom that each step restores. init and remesh are not\n"
           "  steps.\n"
           "- changed by: the calls of a step that change the field, in their order. main is the time loop\n"
           "  itself. A derived field without them changes only in the functions of the column restart.\n"
           "- saved in: the frame, its /Checkpoint group or the marker file; - for none.\n"
           "- restart: read from the frame, the functions that allocate or compute the field (the first one\n"
           "  does so at a restart), not restored (a known gap), or - if a restart does not need it.\n"
           "- in the frame: how current the saved or rebuilt value is.\n"
           "- at a remesh: how the field gets onto the new mesh.\n"
           "- held when: the condition for the run to hold the field.\n"
           "- datasets: the names in the file. ? is in some frames only, * starts several names.\n\n"
           "doc/field-table.md says how to add a field or a function.\n";
    print_section(out, "Nodal scalars", {MPI_NODE_VECTORS(MEMBER_ROW)});
    print_section(out, "Nodal vectors", {MPI_NODE_ARRAYS(MEMBER_ROW)});
    print_section(out, "Element scalars", {MPI_ELEMENT_VECTORS(MEMBER_ROW)});
    print_section(out, "Element tensors", {MPI_ELEMENT_ARRAYS(MEMBER_ROW)});
    print_section(out, "Element corners and material fractions",
                  {MPI_ELEMENT_CORNERS(MEMBER_ROW) MPI_IMMUTABLE_ELEMENT_TABLES(MEMBER_ROW)});
    print_section(out, "Run state, boundaries, sums and scratch", {EVERY_RANK_FIELDS(MEMBER_ROW)});
    print_section(out, "Mesh management, markers, output and surface", {RANK_ZERO_FIELDS(MEMBER_ROW)});
    print_section(out, "Unused members", {UNUSED_FIELDS(MEMBER_ROW)});
    print_section(out, "Other data and computed datasets", {OTHER_DATA(OTHER_ROW)});

    out << "\n## Functions that the run must call, in this order\n\n"
           "init is once, in init(), slow every " << slow_updates_interval << " steps, and isostasy every step of the isostasy\n"
           "adjustment. A function that is called at several places has a row for each, and event is a call\n"
           "without a fixed place. changes: the fields that the call can change in a step, without scratch.\n"
           "Not here: the time loop itself, main above, and compute_mass() and refresh_materials(), which\n"
           "only a changed input needs.\n\n"
           "| function | called in each | when | changes |\n|---|---|---|---|\n";
#define PRINT_CALL(name, cadence, when) \
    out << "| " #name " | " << flag_names(cadence, cadences) << " | " << condition(#when) << " | " \
        << ((cadence) & (STEP|SLOW|EVENT) ? changed_by(#name) : "-") << " |\n";
    UPDATE_CALLS(PRINT_CALL)
#undef PRINT_CALL

    out << "\n## What must follow an update\n\n"
           "After an update of the input, the run must compute the derived fields again.\n\n"
           "| input | derived fields | when |\n|---|---|---|\n";
#define PRINT_INPUT(input, derived, when) \
    out << "| " #input " | " << derived << " | " << condition(#when) << " |\n";
    INPUTS(PRINT_INPUT)
#undef PRINT_INPUT
}


std::string frame_filename(const std::string& modelname, const char *kind, int frame)
{
    char number[16];  // "-2147483648" is 11 characters
    std::snprintf(number, sizeof(number), "%06d", frame);
    return modelname + '.' + kind + '.' + number + ".vtkhdf";
}


static void write_saturation_fields(HDF5Output &bin, const Param &param, const Variables &var)
{
    if (param.control.has_hydraulic_diffusion && (var.mat->has_partial_saturation || var.new_porosity_at_vertex)) {
        double_vec pore_saturation(var.nelem), effective_pore_saturation(var.nelem), relperm(var.nelem), density(var.nelem);
#ifndef ACC
        #pragma omp parallel for default(none) shared(param, var, pore_saturation, effective_pore_saturation, relperm, density)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
        for (int e = 0; e < var.nelem; ++e) {
            ConstConnAccessor conn = (*var.connectivity)[e];
            double se, s;
            const double kr = element_mean_relative_permeability(*var.mat, e, conn, PressureLaws{*var.ppressure}, &se, &s);
            density[e] = hydraulic_bulk_density(param, var, e, s, &s, &se);
            pore_saturation[e] = s;
            effective_pore_saturation[e] = se;
            relperm[e] = kr;
        }
        bin.write_cell_array(pore_saturation, "pore saturation");
        bin.write_cell_array(effective_pore_saturation, "effective pore saturation");
        bin.write_cell_array(relperm, "relative permeability");
        bin.write_cell_array(density, "bulk density");
    }
}

static void write_pore_fields(HDF5Output &bin, const Param &param, const Variables &var)
{
    if (var.porosity && !var.pore_strain)
        bin.write_cell_array(*var.porosity, "porosity");
    if (var.matrix_pressure)
        bin.write_cell_array(*var.matrix_pressure, "matrix pressure");
    write_saturation_fields(bin, param, var);
    if (var.pore_strain || var.mat->permeability_evolution_option) {
        double_vec cell_values(var.nelem), perm(var.nelem);
        for (int e = 0; e < var.nelem; ++e) {
            cell_values[e] = var.mat->phi(e);
            perm[e] = var.mat->perm(e);
        }
        bin.write_cell_array(cell_values, "porosity");
        bin.write_cell_array(perm, "permeability");
        if (var.structural_porosity)
            bin.write_cell_array(*var.structural_porosity, "structural porosity");
        if (var.new_porosity_at_vertex)
            bin.write_point_array(*var.water_saturation_in_new_pores,"created pore saturation");
        if (var.new_porosity_at_vertex || var.mat->evolving_frame()) {
            for (int e = 0; e < var.nelem; ++e) cell_values[e] = var.mat->alpha_biot(e);
            bin.write_cell_array(cell_values,"Biot coefficient");
            for (int e = 0; e < var.nelem; ++e) cell_values[e] = var.mat->bulkm(e);
            bin.write_cell_array(cell_values,"drained bulk modulus");
            for (int e = 0; e < var.nelem; ++e) cell_values[e] = var.mat->shearm(e);
            bin.write_cell_array(cell_values,"drained shear modulus");
        }
    }
    if (var.recoverable_dilation) {
        bin.write_cell_array(*var.recoverable_dilation,"pore dilation");
        bin.write_cell_array(*var.plastic_volume_strain_increment,"plastic volume increment");
    }
    if (var.fixed_stress_buffer) {
        double_vec water(var.nnode);
        for (int n = 0; n < var.nnode; ++n) water[n] = nodal_fluid_mass(param,var,n);
        bin.write_point_array(water,"fluid mass");
        bin.write_point_array(*var.fixed_stress_buffer,"hydraulic split buffer");
        bin.write_point_array(*var.solid_mass,"solid mass");
        bin.write_point_array(*var.solid_capacity,"solid heat capacity");
        bin.write_point_array(*var.pending_temperature,"pending temperature increment");
    }
}


void Output::_write(const Variables& var, bool is_checkpoint, bool disable_averaging,
                    CheckpointStage stage)
{
    // A full window ends on this step: a window opened, and every one ends on a mesh check.
    const bool full_window = window_opened_ && var.steps % average_interval == 0;
    // A regular frame of an averaged run: its dt is the window's.
    const bool averaged = !disable_averaging && full_window;
    // A window ends on a mesh-check step, the only step that remeshes: the frame before the
    // remesh holds the window's averages too.
    // Once per step: a second frame of the step writes what the first one held.
    const bool from_window = full_window && held_step_ != var.steps &&
                             (!disable_averaging || stage == checkpoint_before_remesh);
#ifdef USEMPI
    if (var.mpi) var.mpi->collect(var, from_window);
#endif
    PROFILE_RANGE(__FUNCTION__);
    // The averaging window that this run opened is not saved, so a remesh frame must come at its
    // end. A restart's first frame comes before any window.
    if (is_checkpoint && stage != checkpoint_regular && window_opened_ &&
        var.steps % average_interval != 0)
        die(EXIT_INTERNAL_ASSERT, "Output: a remesh frame lies inside an averaging window.");
    run_time_ns = get_nanoseconds() - start_time;

    double dt = var.dt;
    if (averaged) {
        // time0 is the time after the window's first step: the span holds the
        // average_interval - 1 steps after it.
        dt = (var.time - time0) / (average_interval - 1);
    }
    if (from_window) hold_window_averages(var);
    const bool use_held = is_checkpoint && held_step_ == var.steps;
    // A frame with no averages to hold (a run's first frame, a remesh's frames without them, a
    // frame after a short window) holds the step's own fields under the averaged names too, so
    // that it lists the fields of the other frames.
    const bool alias_averages = !use_held && is_checkpoint &&
                                param_.sim.is_outputting_averaged_fields && average_interval > 1;

    const std::string filename = frame_filename(modelname, "save", frame);
    const bool backup = may_overwrite_ && (frame == start_frame_);
    HDF5Output bin(filename.c_str(), hdf5_compression_level, backup);

    // The frame's metadata, written alike into the frame and its marker file.
    const std::uint64_t id = new_frame_id();
    const auto write_frame_metadata = [&](HDF5Output& out) {
        out.write_fieldData(var.time/YEAR2SEC, "time_yr");
        out.write_fieldData(var.steps, "steps");
        out.write_fieldData(double(run_time_ns) * 1e-9, "walltime_sec");
        out.write_fieldData(id, "frame id");
        out.write_run_provenance(build, cpu, dev, restart_from, peak_rss_gib);
        out.write_scalar(var.time, "time_sec");
        out.write_scalar(dt, "dt_sec");
        out.write_scalar(var.nseg, "nseg");
    };

    bin.write_block_metadata(var, "grid");
    write_frame_metadata(bin);
    bin.write_text("/provenance/cfg", records_.cfg);
    bin.write_text("/provenance/defaults", records_.defaults);
    bin.write_text("/provenance/build", build_snapshot_block());

    bin.write_point_vec_array(*var.vel, "velocity");
    if (use_held) {
        bin.write_point_vec_array(held_.velocity, "velocity averaged");
    } else if (alias_averages) {
        bin.write_array_alias("velocity", "velocity averaged", false);
    }
    
    bin.write_point_array(*var.temperature, "temperature");
    bin.write_point_array(*var.ppressure, "pore pressure");
    write_pore_fields(bin, param_, var);
    bin.write_cell_array(*var.radiogenic_source, "radiogenic source");
    if (var.shear_heating_rate) {
        bin.write_cell_array(*var.shear_heating_rate, "shear heating");
        bin.write_cell_array(*var.pending_shear_heat, "pending shear heat");
    }

    bin.write_cell_array(*var.plstrain, "plastic strain");
    if (var.plastic_pore_content) {
        bin.write_cell_array(*var.plastic_pore_content, "plastic pore content");
        bin.write_cell_array(*var.pending_plastic_pore_content, "pending plastic pore content");
    }

    // The step's own values and the window's averages; a restart reads the increment, not this
    // rate. A fatal-error frame of init() may come before the step's dt; its rate is not finite.
    if (is_checkpoint && var.last_step_dt == 0)
        die(EXIT_INTERNAL_ASSERT, "Output: the plastic strain rate needs the step's dt, which is 0.");
    {
        double_vec rate(var.delta_plstrain->size());
        #pragma omp parallel for default(none) shared(var, rate)
        for (std::size_t e = 0; e < rate.size(); ++e)
            rate[e] = (*var.delta_plstrain)[e] / var.last_step_dt;
        bin.write_cell_array(rate, "plastic strain-rate");
    }
    if (use_held)
        bin.write_cell_array(held_.plastic_strain_rate, "plastic strain-rate averaged");
    else if (alias_averages)
        bin.write_array_alias("plastic strain-rate", "plastic strain-rate averaged", true);

    bin.write_cell_array(*var.strain_rate, "strain-rate");
    if (use_held) {
        bin.write_cell_array(held_.strain_rate, "strain-rate averaged");
    } else if (alias_averages) {
        bin.write_array_alias("strain-rate", "strain-rate averaged", true);
    }

    bin.write_cell_array(*var.strain, "strain");
    bin.write_cell_array(*var.stress, "stress");

    bin.write_cell_array(*var.viscosity, "viscosity");

    if (use_held) {
        bin.write_cell_array(held_.stress, "stress averaged");
    } else if (alias_averages) {
        bin.write_array_alias("stress", "stress averaged", true);
    }

    double_vec tmp(var.nelem);
    #pragma omp parallel for default(none) shared(var, tmp)
    for (int e=0; e<var.nelem; ++e) {
        tmp[e] = var.mat->rho(e);
    }
    bin.write_cell_array(tmp, "density");

    #pragma omp parallel for default(none) shared(var, tmp)
    for (int e=0; e<var.nelem; ++e) {
        tmp[e] = elem_quality(*var.coord, *var.connectivity, *var.volume, e);
    }
    bin.write_cell_array(tmp, "mesh quality");

    if (var.mat->rheol_type & MatProps::rh_rsf) {
        bin.write_cell_array(*var.dyn_fric_coeff, "dynamic friction coefficient");
        bin.write_cell_array(*var.state_variable, "friction state variable");
    }

    #pragma omp parallel for default(none) shared(var, tmp)
    for (int e=0; e<var.nelem; ++e)
        tmp[e] = dominant_material(var, e);
    bin.write_cell_array(tmp, "material");
    write_derived_fields(bin, param_, var, use_held ? held_.strain_rate : *var.strain_rate,
                         use_held ? held_.stress : *var.stress, use_held);

    bin.write_point_vec_array(*var.force, "force");
    if (param_.control.has_PT && var.PT_force_residual_valid)
        bin.write_point_vec_array(*var.force_residual, "PT residual force");

    array_t displacement(var.nnode);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, displacement)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n)
        for (int d = 0; d < NDIMS; ++d)
            displacement[n][d] = (*var.coord)[n][d] - (*var.coord0)[n][d];
    #pragma acc wait
    bin.write_point_vec_array(displacement, "displacement");

    bin.write_point_array(*var.coord0, "coord0");

    bin.write_point_array(*var.bcflag, "bcflag");

    if (is_checkpoint)
        write_checkpoint_arrays(bin, var, stage);
    std::set<std::string> names;

    const std::string marker_filename = frame_filename(modelname, "marker", frame);
    std::optional<HDF5Output> marker_bin;
    if (has_marker_output) {
        const auto write_markers = [&var](HDF5Output& out) {
            for (auto ms=var.markersets.begin(); ms!=var.markersets.end(); ++ms) {
                out.write_block_metadata(var, (*ms)->get_name(), *ms);
                (*ms)->write_save_file(var, out);
            }
        };
        if (param_.sim.has_separate_marker_file) {
            marker_bin.emplace(marker_filename.c_str(), hdf5_compression_level, backup);
            write_markers(*marker_bin);
            if (is_checkpoint) marker_bin->add_names(names);
            // The grid's sizes, of the type the frame's grid block holds them in.
            marker_bin->write_fieldData(long(var.nnode), "nnode");
            marker_bin->write_fieldData(long(var.nelem), "nelem");
            write_frame_metadata(*marker_bin);
        } else {
            write_markers(bin);
        }
    }
    if (is_checkpoint && field_table::field_check) {
        bin.add_names(names);
        std::set<std::string> checkpoint_names;
        bin.add_names(checkpoint_names, "/Checkpoint");
        check_frame(var, names, checkpoint_names);
    }

    // Both files are complete before either gets its name, so that a full disk leaves the frame and
    // the marker file of an earlier run as a pair.
    if (marker_bin) marker_bin->close();
    bin.close();
    if (marker_bin) {
        marker_bin->publish();
    } else {
        // A marker file that an earlier run left under this name is not of this frame.
        if (backup) rename_to_old_backup(marker_filename.c_str());
        else std::remove(marker_filename.c_str());
    }
    bin.publish();   // .info lists only frames that are written completely
    write_info(var, dt);

    if(dt / YEAR2SEC > 0.001)
    {
        std::cout << "  Output # " << frame
              << ", step = " << var.steps
              << ", time = " << std::scientific << std::setprecision(5) << var.time / YEAR2SEC << " yr"
              << ", vmax = " << var.max_global_vel_mag << " m/s"
              << ", dt = " << std::scientific << std::setprecision(5) << dt / YEAR2SEC << " yr"
              << ", wt = ";
        print_time_ns(run_time_ns);
        std::cout << "\n";
    }
    else
    {
        std::cout << "  Output # " << frame
              << ", step = " << var.steps
              << ", time = " << std::scientific << std::setprecision(5) << var.time << " sec"
              << ", vmax = " << var.max_global_vel_mag << " m/s"
              << ", dt = " << std::scientific << std::setprecision(5) << dt<< " sec"
              << ", wt = ";
        print_time_ns(run_time_ns);
        std::cout << "\n";
    }

    if (var.volume_ref) {
        const DriftWork work = drift_work(var);
        if (work.internal > 0)
            std::printf("    Volume drift penalty: %.3g %% of the internal work%s\n", 100 * work.penalty / work.internal,
                        param_.sim.is_restarting ? " since the restart" : "");
    }

    frame ++;
    last_frame_step_ = var.steps;
}


void Output::write(Variables& var)
{
    ScopedTimer timer(var.func_time.output_time);
    _write(var, true);
    // On the frame's mesh, as restart() recomputes it; after _write, which collects it under MPI.
    update_ref_pressure_e(param_, var, *var.ref_pressure_e);
    var.noutput += 1;
}


void Output::write_exact(Variables& var, CheckpointStage stage)
{
    ScopedTimer timer(var.func_time.output_time);
    _write(var, true, true, stage);
    update_ref_pressure_e(param_, var, *var.ref_pressure_e);   // as in write()
    // check for NaN in var
    check_nan(var);
    (var.markersets)[0]->check_marker_elem_consistency(var);
    var.noutput += 1;
}

void Output::write_exact_error(const Variables& var)
{
    if (run_started_) _write(var, false, true);
    // check for NaN in var
    check_nan(var);
    (var.markersets)[0]->check_marker_elem_consistency(var);
}


void Output::read_averages(HDF5Input& bin, const Variables& var)
{
    if (!param_.sim.is_outputting_averaged_fields || average_interval <= 1) return;
    // A frame of a run without averages, or of an older build, may hold some of them or none;
    // the restart's first frames then link the averaged names to the step's own fields. So do
    // those of a frame that links them itself.
    const std::size_t n = var.nnode, e = var.nelem;
    if (bin.rows("velocity averaged") != n || bin.rows("strain-rate averaged") != e ||
        bin.rows("stress averaged") != e || bin.rows("plastic strain-rate averaged") != e ||
        bin.same_object("stress averaged", "stress")) {
        for (const char *name : {"velocity averaged", "strain-rate averaged", "stress averaged",
                                 "plastic strain-rate averaged"})
            bin.mark_read(name);
        return;
    }
    held_.velocity.resize(n, false);
    held_.strain_rate.resize(e, false);
    held_.stress.resize(e, false);
    held_.plastic_strain_rate.resize(e);
    bin.read_array(held_.velocity, "velocity averaged");
    bin.read_array(held_.strain_rate, "strain-rate averaged");
    bin.read_array(held_.stress, "stress averaged");
    bin.read_array(held_.plastic_strain_rate, "plastic strain-rate averaged");
    held_step_ = var.steps;
}


void Output::hold_window_averages(const Variables& var)
{
    // time0 is the time after the window's first step: the rates span the average_interval - 1
    // steps after it, and the stress sum holds one sample per step of the window.
    const double inv_dt = 1.0 / (var.time - time0);
    const double inv_n = 1.0 / average_interval;
    held_.velocity.resize(coord0.size(), false);
    held_.strain_rate.resize(strain0.size(), false);
    held_.stress.resize(stress_avg.size(), false);
    held_.plastic_strain_rate.resize(delta_plstrain_avg.size());

    // velocity = displacement / delta_t; strain rate = delta_strain / delta_t
    const double *c = var.coord->data(), *c0 = coord0.data();
    double *v = held_.velocity.data();
    #pragma omp parallel for default(none) shared(c, c0, v) firstprivate(inv_dt)
    for (int i=0; i<coord0.num_elements(); ++i)
        v[i] = (c[i] - c0[i]) * inv_dt;
    const double *e = var.strain->data(), *e0 = strain0.data(), *s = stress_avg.data();
    double *er = held_.strain_rate.data(), *sa = held_.stress.data();
    #pragma omp parallel for default(none) shared(e, e0, s, er, sa) firstprivate(inv_dt, inv_n)
    for (int i=0; i<strain0.num_elements(); ++i) {
        er[i] = (e[i] - e0[i]) * inv_dt;
        sa[i] = s[i] * inv_n;
    }
    const double *dp = delta_plstrain_avg.data();
    double *pr = held_.plastic_strain_rate.data();
    const int ne = delta_plstrain_avg.size();
    #pragma omp parallel for default(none) shared(dp, pr) firstprivate(inv_dt, ne)
    for (int i=0; i<ne; ++i)
        pr[i] = dp[i] * inv_dt;
    held_step_ = var.steps;
}


void Output::average_fields(Variables& var)
{
    MARK_CALL(var);
    // The step on which the average_fields() below opens a window, here or on the compute ranks.
    if (var.steps % average_interval == 1) {
        window_opened_ = true;
        awaits_window_ = false;
    }
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Average, var)) return;
#endif
    // The restore of the bottom is no flow: its moves and strain jumps go to the window's start.
    // The step that opens the window has them there already. The size is read before the kernels
    // below start: they use coord0, and a host read then takes its page off the GPU.
    const bool correct_start = param_.mesh.is_restoring_bottom_every_step && coord0.size() > 0 &&
                               var.steps % average_interval != 1;
    average_fields(var, average_interval, time0, coord0, strain0, stress_avg, delta_plstrain_avg);
    if (correct_start) {
        const int nbot = var.nbottom_nodes, ntop = var.ntop_elems, nelem = var.nboundary_elems;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var) firstprivate(nbot) if(nbot >= min_threaded_loop)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(nbot)
        for (int i=0; i<nbot; ++i) {
            const int n = (*var.bnodes[iboundz0])[i];
            coord0[n][NDIMS-1] -= (*var.vel)[n][NDIMS-1] * var.motion_dt;
        }
#ifndef ACC
        #pragma omp parallel for default(none) shared(var) firstprivate(ntop, nelem) if(nelem - ntop >= min_threaded_loop)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(ntop, nelem)
        for (int i=ntop; i<nelem; ++i)
            for (int j=0; j<NSTR; ++j)
                strain0[(*var.boundary_elems)[i]][j] += (*var.bottom_strain_jump)[i-ntop][j];
    }
    // The writers and ~Output (via end()) read these buffers on the host.
    #pragma acc wait
}

void Output::average_fields(const Variables& var, int interval, double& time0,
                           array_t& coord0, tensor_t& strain0,
                           tensor_t& stress_avg, double_vec& delta_plstrain_avg)
{
    if (interval <= 1) return;
    const int coord_components = NDIMS, tensor_components = NSTR;
    // In the first time step of each interval, some old fields are
    // stored for later use.
    // It is guaranteed that remeshing won't occur within the interval.
    // In GPU builds the loops run on the device: a host loop here would pull
    // the managed fields off the device every step.
    if (var.steps % interval == 1) {
        time0 = var.time;
        const int nn = mpi_node_end(var), ne = mpi_element_end(var);
        coord0.resize(nn, false);strain0.resize(ne, false);stress_avg.resize(ne, false);
        delta_plstrain_avg.resize(ne);
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, coord0) firstprivate(nn, coord_components) collapse(2)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(nn, coord_components) collapse(2)
        for (int c=0; c<coord_components; ++c)
            for (int n=0; n<nn; ++n) coord0[n][c] = (*var.coord)[n][c];
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, strain0, stress_avg) firstprivate(ne, tensor_components) collapse(2)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(ne, tensor_components) collapse(2)
        for (int c=0; c<tensor_components; ++c)
            for (int e=0; e<ne; ++e) {
                strain0[e][c] = (*var.strain)[e][c];
                stress_avg[e][c] = (*var.stress)[e][c];
            }

        // The rates are differences from the snapshots above, which hold the state
        // after this step, so the plastic increments count from the next step on.
        double *dp_avg = delta_plstrain_avg.data();
        const int n = delta_plstrain_avg.size();
#ifndef ACC
        #pragma omp parallel for default(none) shared(dp_avg) firstprivate(n)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(n)
        for (int i=0; i<n; ++i) {
            dp_avg[i] = 0.0;
        }
    }
    else {
        // Averaging stress & plastic strain
        // (PS: dt-weighted average would be better, but difficult to do)
        const int ne = stress_avg.size();
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, stress_avg) firstprivate(ne, tensor_components) collapse(2)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(ne, tensor_components) collapse(2)
        for (int c=0; c<tensor_components; ++c)
            for (int e=0; e<ne; ++e) stress_avg[e][c] += (*var.stress)[e][c];

        double *dp_avg = delta_plstrain_avg.data();
        const double *dp = var.delta_plstrain->data();
        const int n = delta_plstrain_avg.size();
#ifndef ACC
        #pragma omp parallel for default(none) shared(dp_avg, dp) firstprivate(n)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(n)
        for (int i=0; i<n; ++i) {
            dp_avg[i] += dp[i];
        }
    }
}


static void write_pore_model(HDF5Output &bin, const Param &param, const Variables &var)
{
    if (var.pending_shear_heat)
        bin.write_scalar(1, "shear heat version");
    if (var.new_porosity_at_vertex) bin.write_aux_array(*var.new_porosity_at_vertex,"created pore volume fractions");
    if (param.control.porosity_evolution_option == 2)
        bin.write_scalar(2,"transport porosity model");
    if (var.fixed_stress_buffer) {
        bin.write_scalar(1,"hydraulic content model");
        bin.write_scalar(2,"hydraulic coupling version");
        bin.write_scalar(int(var.fluid_pressure_consumed),"hydraulic pressure consumed");
        bin.write_scalar(var.fluid_reference_temperature,"fluid reference temperature");
        const auto reference = hydraulic_reference(param);
        bin.write_aux_array(reference,"hydraulic reference law");
    }
    if (hydraulic_strain_form(param))
        bin.write_scalar(1, "physical hydraulic step");
    if (hydraulic_uses_drained_wave_limit(param))
        bin.write_scalar(1, "drained hydraulic timestep");
}

static void write_pore_history(HDF5Output &bin, const Param &param, const Variables &var)
{
    if (param.control.has_hydraulic_diffusion && var.fluid_balance)
        bin.write_aux_array(*var.fluid_balance, var.fixed_stress_buffer ? "fluid mass balance" : "fluid balance");
    if (var.energy_balance) {
        bin.write_aux_array(*var.energy_balance,"sensible energy balance");
        bin.write_aux_array(var.split_energy_balance,"fixed-stress energy balance");
    }
    if (param.mat.nmat > 1) bin.write_scalar(1, "mixture version");
    if (var.pore_strain) {
        bin.write_scalar(param.mat.nmat > 1 ? 2 : 1, "pore closure version");
        bin.write_cell_array(*var.pore_strain, "pore strain");
    }
}


// The state a restart needs beyond the fields of every frame, into the frame's /Checkpoint group.
void Output::write_checkpoint_arrays(HDF5Output& bin, const Variables& var,
                                     CheckpointStage stage) const
{
    const HDF5Output::CheckpointScope checkpoint(bin);
    if (var.material_fractions) {
        const std::size_t nmat = param_.mat.nmat;
        double_vec fractions(std::size_t(var.nelem) * nmat);
        for (int e = 0; e < var.nelem; ++e)
            std::copy((*var.material_fractions)[e].begin(), (*var.material_fractions)[e].end(),
                      fractions.begin() + std::size_t(e) * nmat);
        bin.write_aux_array(fractions, "material volume fractions");
    }

    bin.write_scalar(var.info_display_next_step, "info_display_next_step");
    bin.write_scalar(var.compensation_pressure, "compensation_pressure");
    if (var.side_reference)
        bin.write_aux_array(var.side_reference->pack(), "side wall support reference");
    bin.write_scalar(var.bottom_temperature, "bottom_temperature");
    bin.write_scalar(var.dt, "dt");
    bin.write_scalar(var.max_vbc_val, "max_vbc_val");
    write_pore_model(bin, param_, var);
    bin.write_scalar(var.motion_dt, "motion dt");
    bin.write_scalar(1, "motion dt version");
    bin.write_scalar(var.last_step_dt, "last step dt");
    bin.write_cell_array(*var.delta_plstrain, "plastic strain increment");
    bin.write_scalar(var.max_global_vel_mag, "max_global_vel_mag");
    bin.write_scalar(var.reference_frame_time, "reference_frame_time");
    if (var.earthquake) {
        bin.write_scalar(int(var.earthquake->in_earthquake_mode), "earthquake in progress");
        bin.write_scalar(var.earthquake->last_output_step, "earthquake last output step");
        bin.write_aux_array(var.earthquake->cumulative_moment_by_mat, "earthquake moment");
    }
    if (var.gospl_coupling) {
        bin.write_scalar(var.gospl_coupling->steps, "gospl coupling steps");
        bin.write_scalar(var.gospl_coupling->years, "gospl coupling years");
        bin.write_scalar(var.gospl_coupling->remeshes, "gospl coupling remeshes");
        bin.write_aux_array(var.gospl_coupling->surface, "gospl coupling surface");
    }

    bin.write_scalar(var.last_remesh_time, "last_remesh_time");
    {
        // The boundary normals of the starting mesh, which a restart keeps.
        double_vec normals(nbdrytypes * NDIMS);
        for (int i=0; i<nbdrytypes; ++i)
            for (int d=0; d<NDIMS; ++d) normals[i*NDIMS + d] = (*var.bnormals)[i][d];
        bin.write_aux_array(normals, "boundary normals");
    }
    if (!param_.control.has_PT) {
        // The run's velocity boundary conditions in force now, which a restart compares.
        const double_vec vbc = vbc_controls(param_, var);
        bin.write_scalar(vbc_controls_version, "boundary condition controls version");
        bin.write_scalar(static_cast<int>(vbc.size()), "boundary condition control count");
        bin.write_aux_array(vbc, "boundary condition controls");
        if (param_.bc.vbc_z1 == 8)
            bin.write_scalar(1, "rigid top platen");
    }
    const double_vec controls = dt_controls(param_);
    bin.write_scalar(dt_controls_version, "dt controls version");
    bin.write_aux_array(controls, "dt controls");
    // An automatic dynamic step is capped by the stiffest element's P-wave; a restart with other
    // inputs, or from a checkpoint without them, recomputes it instead of reusing the saved one.
    if (!param_.control.is_quasi_static && param_.control.fixed_dt == 0)
        bin.write_aux_array(dynamic_step_inputs(param_), "dynamic step inputs");
    const MonitorCheckpoint monitor = monitor_checkpoint(param_, var);
    write_material_points(bin, "monitor", monitor.elements, monitor.weights, &monitor.positions);
    // Sources fixed in the material: where a restart continues them.
    write_material_points(bin, "fluid", var.fluid_points.element, var.fluid_points.weight);
    write_material_points(bin, "heat", var.heat_points.element, var.heat_points.weight);
    const WellPieces &pieces = var.well_pieces;
    if (!var.fluid_points.element.empty() || !var.heat_points.element.empty() || !pieces.element.empty()) {
        const SourcePositions input = configured_source_positions(param_);
        if (!input.fluid.empty()) bin.write_aux_array(input.fluid, "fluid source input coordinates");
        if (!input.heat.empty()) bin.write_aux_array(input.heat, "heat source input coordinates");
        if (!input.wells.empty()) bin.write_aux_array(input.wells, "well screen input coordinates");
    }
    if (!pieces.element.empty()) {
        bin.write_scalar(int(pieces.element.size()), "well piece count");
        bin.write_aux_array(pieces.well, "well piece wells");
        bin.write_aux_array(pieces.element, "well piece elements");
        bin.write_aux_array(pieces.start, "well piece starts");
        bin.write_aux_array(pieces.end, "well piece ends");
        bin.write_aux_array(pieces.mean, "well piece means");
        bin.write_aux_array(pieces.length, "well piece lengths");
    }
    write_pore_history(bin, param_, var);
    if (param_.control.has_hydraulic_diffusion)
        bin.write_point_array(*var.pending_pressure_drop, "pending pore pressure increment");
    if (param_.control.hydraulic_dt_multiplier != 1)
        bin.write_scalar(param_.control.hydraulic_dt_multiplier, "hydraulic timestep ratio");
    write_prescribed_slip_checkpoint(param_, var, bin);
    if (param_.control.has_PT) {
        if (param_.control.PT_use_running_scale) {
            bin.write_scalar(var.PT_initial_residual_max, "PT initial residual maximum");
            bin.write_scalar(static_cast<int>(var.PT_skip_scale_update), "PT skip scale update");
        }
        bin.write_scalar(static_cast<int>(var.initial_equilibrium_done), "initial equilibrium done");
    }
    bin.write_scalar(var.output_start_time, "output start time");
    bin.write_scalar(var.output_start_step, "output start step");
    bin.write_scalar(var.output_next_regular_frame, "next regular frame");
    bin.write_scalar(param_.sim.output_step_interval, "output step interval");
    bin.write_scalar(param_.sim.output_time_interval_in_yr, "output time interval");
    bin.write_scalar(var.nremesh_prior + var.nremesh, "nremesh");
    bin.write_scalar(static_cast<int>(stage), "checkpoint stage");

    bin.write_aux_array(*var.segment, "segment");
    bin.write_aux_array(*var.segflag, "segflag");
    // regattr is not written: a restart does not need it.

    bin.write_aux_array(*var.surfinfo.edvacc_surf, "dv surface acc");
    {   // which top facet each "dv surface acc" entry belongs to: a restart matches them by facet
        const int_vec ids = top_facet_ids(var);
        bin.write_aux_array(ids, "dv surface acc facets");
    }
    bin.write_point_array(*var.surfinfo.dhacc, "dhacc");
    if (var.bottom_inflow) bin.write_point_array(*var.bottom_inflow, "bottom inflow");

    bin.write_cell_array(*var.volume_old, "volume_old");
    bin.write_cell_array(*var.plstrain_remesh, "plstrain_remesh");
    if (var.volume_ref) bin.write_cell_array(*var.volume_ref, "volume_ref");
    if (var.vel_highpass_mean) {
        bin.write_point_array(*var.vel_highpass_mean, "high-pass mean velocity");
        bin.write_scalar(var.highpass_rate, "high-pass damping rate");
        bin.write_scalar(var.highpass_averaging_time, "high-pass averaging time");
    }
    bin.write_point_array(*var.init_elem_size_n, "init_elem_size_n");
    bin.write_point_array(*var.refined_elem_size_n, "refined_elem_size_n");
    // The last surface-process dh: a PT-loop remesh in the first step after a restart reads it (R3,
    // compute_metric_field) before surface_processes refreshes it. Per node: a restart re-sorts
    // surfinfo.top_nodes by x.
    {
        double_vec dh_n(var.nnode, 0.0);
        for (int i = 0; i < var.surfinfo.ntop; ++i)
            dh_n[(*var.surfinfo.top_nodes)[i]] = (*var.surfinfo.dh)[i];
        bin.write_point_array(dh_n, "surface dh");
    }
    // compute_dt reads it, and a restart can call compute_dt (a resumed remesh, changed dt
    // controls) before surface_processes sets it again.
    bin.write_scalar(var.surfinfo.max_surf_vel, "max_surf_vel");

    // Restored side-wall columns (remeshing_option 13, SideProfile): side_prof_sizes = {nnode,
    // nelem, 2D node-support size / 3D facet count}, NSIDEWALL each, then the per-wall arrays.
    {
        char aname[64];
        int_vec psz(3 * NSIDEWALL, 0);
        for (int t = 0; t < NSIDEWALL; ++t) {
            const SideProfile &prof = var.side_profile[t];
            psz[t]                 = prof.nnode();
            psz[NSIDEWALL + t]     = prof.nelem();
#ifdef THREED
            psz[2 * NSIDEWALL + t] = prof.nfacet();
#else
            psz[2 * NSIDEWALL + t] = (int)prof.node_support_arr.size();
#endif
        }
        // also with every column erased: the kept wall shifts continue the entry reference
        if (has_side_profiles(var)) {
            bin.write_aux_array(psz, "side_prof_sizes");
            double_vec shifts(NSIDEWALL), rises(NSIDEWALL);
            for (int t = 0; t < NSIDEWALL; ++t) {
                shifts[t] = var.side_profile[t].wall_shift;
                rises[t]  = var.side_profile[t].top_rise;
            }
            bin.write_aux_array(shifts, "side_prof_wall_shift");
            bin.write_aux_array(rises, "side_prof_top_rise");
            for (int t = 0; t < NSIDEWALL; ++t) {
                const SideProfile &prof = var.side_profile[t];
                if (prof.empty()) continue;
                auto wrd = [&](const double_vec &a, const char *name) {
                    std::snprintf(aname, 64, "side_prof_%s.%s", name, SIDEWALL_NAME[t]);
                    bin.write_aux_array(a, aname);
                };
                auto wri = [&](const int_vec &a, const char *name) {
                    std::snprintf(aname, 64, "side_prof_%s.%s", name, SIDEWALL_NAME[t]);
                    bin.write_aux_array(a, aname);
                };
                wrd(prof.node_reldepth, "node_reldepth");
                wrd(prof.node_coord0_z, "node_coord0_z");
                wrd(prof.node_temperature, "node_temperature");
                wrd(prof.node_init_elem_size, "node_init_elem_size");
#ifdef THREED
                wrd(prof.node_strike, "node_strike");
                wri(prof.facet_node, "facet_node");
                wri(prof.facet_elem, "facet_elem");
#else
                wri(prof.node_support_idx, "node_support_idx");
                wri(prof.node_support_arr, "node_support_arr");
                wrd(prof.elem_reldepth, "elem_reldepth");
#endif
                wri(prof.elem_mattype, "elem_mattype");
                wrd(prof.elem_radiogenic_source, "elem_radiogenic_source");
            }
        }
    }
    if (param_.mat.is_plane_strain)
        bin.write_cell_array(*var.stressyy, "stressyy");
    // Serialize the cached marker-cell index (mat.phase_change_option 3, see
    // VirtualTopology in mesh.hpp) so a restart carries forward the EXACT lagged
    // binning the continuous run had at this step, instead of a fresher rebuild
    // against current marker positions -- serpentinization reads this index
    // every phase_changes() step, so a mismatch here can change which markers
    // convert and make the restarted run diverge. vtopo_int is variable length,
    // so vtopo_len records its size for read_array() to pre-size the buffer
    // on restart. (var.vtopo is null unless uses_serpentinization_grid() ->
    // nothing written.)
    if (var.vtopo) {
        int_vec vt_i;
        double_vec vt_d;
        var.vtopo->serialize(vt_i, vt_d);
        int_vec vt_len(1, static_cast<int>(vt_i.size()));
        bin.write_aux_array(vt_len, "vtopo_len");
        bin.write_aux_array(vt_i, "vtopo_int");
        bin.write_aux_array(vt_d, "vtopo_dbl");
        // vtopo_dbl is variable length too (VirtualTopology::serialize()), so
        // its length is recorded alongside vtopo_len for the restart reader.
        int_vec vt_dlen(1, static_cast<int>(vt_d.size()));
        bin.write_aux_array(vt_dlen, "vtopo_dbl_len");
    }
}
