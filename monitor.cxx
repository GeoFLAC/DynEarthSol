#include <algorithm>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>
#include <tuple>
#include <vector>

#include <sys/types.h>
#include <unistd.h>

#include "constants.hpp"
#include "monitor.hpp"
#include "barycentric-fn.hpp"
#include "mpi_simulation.hpp"
#include "geometry.hpp"
#include "matprops.hpp"
#include "utils.hpp"

namespace {

// A point is located by its containing element and barycentric weights, as a marker is: it moves
// with the mesh (follows the material) and is relocated by its position after a remesh.
struct MonitorPointState {
    int id = -1;
    double position[NDIMS] = {0.0};          // material position before a remesh or from a restart
    int elem = -1;                           // containing element, -1 outside the mesh
    double weight[NODES_PER_ELEM] = {0.0};
    int node_id = -1;                        // node nearest the point
    int elem_id = -1;                        // element sampled: containing (particle) or nearest centroid (grid)
    bool warned_outside = false;
    std::FILE* fp = nullptr;
};

// The last CSV column, row: what a row records.
enum MonitorRowKind {
    monitor_row_regular = 0,        // the step_interval series
    monitor_row_before_remesh = 1,  // the state just before a remesh
    monitor_row_after_remesh = 2    // the remapped state just after it
};

struct MonitorManager {
    bool initialized = false;
    int last_written_step = std::numeric_limits<int>::min();
    std::vector<MonitorPointState> points;
};

MonitorManager g_monitor;

struct MonitorCsvRestartPlan {
    bool exists = false;
    bool has_checkpoint_row = false;
    off_t keep_bytes = 0;
    std::vector<std::tuple<int, int, double> > row_keys;   // step, row kind, time
};

void monitor_csv_restart_error(const std::string& filename,
                               const std::string& detail)
{
    die_error(EXIT_IO_RESTART, "monitor restart file '", filename, "' ", detail, ".");
}

void monitor_csv_io_error(const std::string& filename, const char* operation,
                          ExitCode code)
{
    std::cerr << "Error: cannot " << operation << " monitor file '"
              << filename << "'.\n";
    die(code);
}

inline const char* axis_name(const int d)
{
#ifdef THREED
    static const char* kAxis[3] = {"x", "y", "z"};
#else
    static const char* kAxis[2] = {"x", "z"};
#endif
    return kAxis[d];
}

inline void csv_write_sep(std::FILE* fp, bool& first)
{
    if (!first) std::fputc(',', fp);
    first = false;
}

inline void csv_append_name(std::string& header, const char* name, bool& first)
{
    if (!first) header.push_back(',');
    first = false;
    header += name;
}

inline void csv_write_int(std::FILE* fp, int v, bool& first)
{
    csv_write_sep(fp, first);
    std::fprintf(fp, "%d", v);
}

inline void csv_write_double(std::FILE* fp, double v, bool& first)
{
    csv_write_sep(fp, first);
    if (std::isnan(v)) std::fputs("nan", fp);
    else if (std::isinf(v)) std::fputs((v > 0) ? "inf" : "-inf", fp);
    else std::fprintf(fp, "%.17e", v);
}

void append_component_header(std::string& header, const char* prefix, int ncomp,
                             bool& first)
{
    for (int i = 0; i < ncomp; ++i) {
        char name[64];
        std::snprintf(name, sizeof(name), "%s_%d", prefix, i);
        csv_append_name(header, name, first);
    }
}

std::string make_csv_header(const Param& param)
{
    std::string header;
    bool first = true;
    csv_append_name(header, "step", first);
    csv_append_name(header, "time_s", first);
    for (int d = 0; d < NDIMS; ++d) {
        char name[32];
        std::snprintf(name, sizeof(name), "query_%s", axis_name(d));
        csv_append_name(header, name, first);
    }
    csv_append_name(header, "matched_node", first);
    csv_append_name(header, "matched_elem", first);

    if (param.monitor.output_coord) {
        for (int d = 0; d < NDIMS; ++d) {
            char name[32];
            std::snprintf(name, sizeof(name), "coord_%s", axis_name(d));
            csv_append_name(header, name, first);
        }
    }
    if (param.monitor.output_velocity) {
        for (int d = 0; d < NDIMS; ++d) {
            char name[32];
            std::snprintf(name, sizeof(name), "velocity_%s", axis_name(d));
            csv_append_name(header, name, first);
        }
    }
    if (param.monitor.output_force) {
        for (int d = 0; d < NDIMS; ++d) {
            char name[32];
            std::snprintf(name, sizeof(name), "force_%s", axis_name(d));
            csv_append_name(header, name, first);
        }
    }
    if (param.monitor.output_temperature) csv_append_name(header, "temperature", first);
    if (param.monitor.output_pore_pressure) csv_append_name(header, "pore_pressure", first);
    if (param.monitor.output_bcflag) csv_append_name(header, "bcflag", first);

    if (param.monitor.output_stress) append_component_header(header, "stress", NSTR, first);
    if (param.monitor.output_strain) append_component_header(header, "strain", NSTR, first);
    if (param.monitor.output_strain_rate) append_component_header(header, "strain_rate", NSTR, first);
    if (param.monitor.output_plastic_strain) csv_append_name(header, "plastic_strain", first);
    if (param.monitor.output_plastic_strain_rate) csv_append_name(header, "plastic_strain_rate", first);
    if (param.monitor.output_radiogenic_source) csv_append_name(header, "radiogenic_source", first);
    if (param.monitor.output_density) csv_append_name(header, "density", first);
    if (param.monitor.output_mesh_quality) csv_append_name(header, "mesh_quality", first);
    if (param.monitor.output_viscosity) csv_append_name(header, "viscosity", first);
    if (param.monitor.output_material) csv_append_name(header, "material", first);
    if (param.monitor.output_dynamic_friction) csv_append_name(header, "dynamic_friction", first);
    if (param.monitor.output_state_variable) csv_append_name(header, "state_variable", first);
    csv_append_name(header, "row", first);

    return header;
}

bool write_csv_header(std::FILE* fp, const Param& param)
{
    const std::string header = make_csv_header(param);
    return std::fwrite(header.data(), 1, header.size(), fp) == header.size() &&
           std::fputc('\n', fp) != EOF;
}

template <typename T>
double distance2_nd(T a, const double* b)
{
    double d2 = 0.0;
    for (int d = 0; d < NDIMS; ++d) {
        const double dv = a[d] - b[d];
        d2 += dv * dv;
    }
    return d2;
}

int find_nearest_node_id(const Variables& var, const double q[NDIMS])
{
    double min_d2 = std::numeric_limits<double>::infinity();
    int best = -1;
    for (int n = 0; n < var.nnode; ++n) {
        const double d2 = distance2_nd((*var.coord)[n], q);
        if (d2 < min_d2) {
            min_d2 = d2;
            best = n;
        }
    }
    return best;
}

// The element whose centroid is nearest q.
int find_nearest_elem_id(const Variables& var, const double q[NDIMS])
{
    double min_d2 = std::numeric_limits<double>::infinity();
    int best = -1;
    double c[NDIMS];
    for (int e = 0; e < var.nelem; ++e) {
        ConstArrayIndirectAccessor coord = var.coord->view_const((*var.connectivity)[e]);
        for (int d = 0; d < NDIMS; ++d) c[d] = 0.0;
        for (int k = 0; k < NODES_PER_ELEM; ++k) {
            for (int d = 0; d < NDIMS; ++d) c[d] += coord[k][d];
        }
        const double inv_n = 1.0 / static_cast<double>(NODES_PER_ELEM);
        for (int d = 0; d < NDIMS; ++d) c[d] *= inv_n;
        const double d2 = distance2_nd(c, q);
        if (d2 < min_d2) {
            min_d2 = d2;
            best = e;
        }
    }
    return best;
}

// Containing element and barycentric weights of q; elem = -1 if q is outside the mesh.
void locate(const Variables& var, const Barycentric_transformation& bary,
            const double q[NDIMS], MonitorPointState& p)
{
    p.elem = -1;
    for (int e = 0; e < var.nelem; ++e) {
        double eta[NDIMS];
        bary.transform(q, e, eta);
        if (!bary.is_inside(eta)) continue;
        double last = 1.0;
        for (int d = 0; d < NDIMS; ++d) {
            p.weight[d] = eta[d];
            last -= eta[d];
        }
        p.weight[NDIMS] = last;
        p.elem = e;
        return;
    }
}

// Current position of the material point, carried by the mesh; its last position once outside it.
void current_position(const Variables& var, const MonitorPointState& p, double x[NDIMS])
{
    if (p.elem < 0) {
        for (int d = 0; d < NDIMS; ++d) x[d] = p.position[d];
        return;
    }
    barycentric_point(var, p.elem, p.weight, x);
}

// Before a row is written: the node, and for grid the element, nearest the point.
void bind(const Param& param, const Variables& var, MonitorPointState& p)
{
    double x[NDIMS];
    current_position(var, p, x);
    p.node_id = find_nearest_node_id(var, x);
    p.elem_id = param.monitor.point_type == monitor_point_particle ? p.elem : find_nearest_elem_id(var, x);
    if (p.elem < 0 && !p.warned_outside) {
        std::cerr << "Warning: monitor point " << p.id << " has left the mesh; "
                  << (param.monitor.point_type == monitor_point_particle ? "its values are NaN.\n"
                                                                         : "it reports the nearest node.\n");
        p.warned_outside = true;
    }
}

std::string monitor_filename(const Param& param, int point_id)
{
    char suffix[64];
    std::snprintf(suffix, sizeof(suffix), "_point_%d.csv", point_id);
    return param.monitor.output_prefix + suffix;
}

bool read_monitor_csv_line(std::FILE* fp, const std::string& filename,
                           std::string& line,
                           off_t& end_offset)
{
    line.clear();
    int ch = 0;
    while ((ch = std::fgetc(fp)) != EOF) {
        line.push_back(static_cast<char>(ch));
        if (ch == '\n') break;
    }
    if (ch == EOF) {
        if (std::ferror(fp))
            monitor_csv_io_error(filename, "read", EXIT_IO_RW);
        if (line.empty()) return false;
        monitor_csv_restart_error(filename, "has an unterminated final row");
    }

    end_offset = ftello(fp);
    if (end_offset < 0)
        monitor_csv_io_error(filename, "locate rows in", EXIT_IO_RW);

    line.erase(line.size() - 1); // terminal '\n'
    if (!line.empty() && line[line.size() - 1] == '\r')
        line.erase(line.size() - 1);
    if (line.find('\r') != std::string::npos ||
        line.find('\n') != std::string::npos ||
        line.find('\0') != std::string::npos) {
        monitor_csv_restart_error(filename, "contains an invalid row delimiter");
    }
    return true;
}

std::size_t monitor_csv_column_count(const std::string& line)
{
    return 1 + static_cast<std::size_t>(
        std::count(line.begin(), line.end(), ','));
}

void parse_monitor_csv_key(const std::string& filename,
                           const std::string& line,
                           int& step, double& time)
{
    const char* begin = line.c_str();
    char* end = nullptr;
    errno = 0;
    const long parsed_step = std::strtol(begin, &end, 10);
    if (end == begin || *end != ',' || errno == ERANGE ||
        parsed_step < 0 || parsed_step > INT_MAX) {
        monitor_csv_restart_error(filename, "has a malformed step column");
    }

    begin = end + 1;
    const double parsed_time = std::strtod(begin, &end);
    if (end == begin || (*end != ',' && *end != '\0') ||
        !std::isfinite(parsed_time)) {
        monitor_csv_restart_error(filename, "has a malformed time_s column");
    }

    step = static_cast<int>(parsed_step);
    time = parsed_time;
}

int parse_monitor_csv_kind(const std::string& filename, const std::string& line)
{
    const std::size_t comma = line.rfind(',');
    const char* begin = line.c_str() + (comma == std::string::npos ? 0 : comma + 1);
    char* end = nullptr;
    const long kind = std::strtol(begin, &end, 10);
    if (end == begin || *end != '\0' || kind < monitor_row_regular || kind > monitor_row_after_remesh)
        monitor_csv_restart_error(filename, "has a malformed row column");
    return static_cast<int>(kind);
}

MonitorCsvRestartPlan inspect_monitor_restart_file(
    const Param& param, const Variables& var, const std::string& filename)
{
    MonitorCsvRestartPlan plan;
    errno = 0;
    std::FILE* fp = std::fopen(filename.c_str(), "rb");
    if (fp == nullptr) {
        if (errno == ENOENT) return plan;
        monitor_csv_io_error(filename, "open", EXIT_IO_OPEN);
    }
    plan.exists = true;

    const std::string expected_header = make_csv_header(param);
    const std::size_t expected_columns = monitor_csv_column_count(expected_header);
    off_t line_end = 0;
    std::string line;

    if (param.monitor.write_header) {
        if (!read_monitor_csv_line(fp, filename, line, line_end)) {
            monitor_csv_restart_error(filename, "is missing its CSV header");
        }
        if (line != expected_header) {
            monitor_csv_restart_error(
                filename, "has a header that does not match the current monitor schema");
        }
        plan.keep_bytes = line_end;
    }

    bool have_previous = false;
    int previous_step = -1;
    int previous_kind = -1;
    double previous_time = 0.0;

    // Keep the rows up to the checkpoint's regular row. The rest, including the
    // checkpoint step's remesh rows that the restart repeats, is rewritten unread.
    // A frame written after the remesh keeps that step's remesh rows: the restart
    // does not repeat the remesh.
    while (read_monitor_csv_line(fp, filename, line, line_end)) {
        int step = -1;
        double time = 0.0;
        parse_monitor_csv_key(filename, line, step, time);
        if (step > var.steps) break;
        if (monitor_csv_column_count(line) != expected_columns) {
            monitor_csv_restart_error(
                filename, "has a data row with the wrong number of columns");
        }
        const int kind = parse_monitor_csv_kind(filename,line);
        if (step == var.steps && kind != monitor_row_regular &&
            var.checkpoint_stage != checkpoint_after_remesh) break;

        if (kind == monitor_row_regular && step != 0 && step % param.monitor.step_interval != 0) {
            monitor_csv_restart_error(
                filename, "does not match the current monitor step interval");
        }
        if (have_previous) {
            if (step < previous_step || time < previous_time) {
                monitor_csv_restart_error(
                    filename, "has non-monotonic step/time rows");
            }
            // Rows of one step follow the order they are written in: regular, before, after.
            if (step == previous_step && (time != previous_time || kind <= previous_kind)) {
                monitor_csv_restart_error(
                    filename, "has duplicate or out-of-order rows for one step");
            }
        }
        if (step == var.steps) {
            if (time != var.time) {
                monitor_csv_restart_error(
                    filename, "has a checkpoint step with a different time");
            }
            plan.has_checkpoint_row = true;
        }
        else if (time > var.time) {
            monitor_csv_restart_error(
                filename, "has a pre-checkpoint step after the checkpoint time");
        }

        plan.keep_bytes = line_end;
        plan.row_keys.push_back(std::make_tuple(step, kind, time));
        have_previous = true;
        previous_step = step;
        previous_kind = kind;
        previous_time = time;
    }

    if (var.steps % param.monitor.step_interval == 0 &&
        !plan.has_checkpoint_row) {
        monitor_csv_restart_error(
            filename, "is missing the row corresponding to the restart checkpoint");
    }

    if (std::fclose(fp) != 0)
        monitor_csv_io_error(filename, "close", EXIT_IO_RW);
    return plan;
}

void open_monitor_files_fresh(const Param& param, MonitorManager& manager)
{
    for (std::size_t i = 0; i < manager.points.size(); ++i) {
        MonitorPointState& p = manager.points[i];
        const std::string filename = monitor_filename(param, p.id);
        p.fp = std::fopen(filename.c_str(), "w");
        if (!p.fp)
            monitor_csv_io_error(filename, "open", EXIT_IO_OPEN);
        if (param.monitor.write_header) {
            if (!write_csv_header(p.fp, param))
                monitor_csv_io_error(filename, "write", EXIT_IO_RW);
            if (std::fflush(p.fp) != 0)
                monitor_csv_io_error(filename, "flush", EXIT_IO_RW);
        }
    }
}

void open_monitor_files_restart(const Param& param, const Variables& var,
                                MonitorManager& manager)
{
    std::vector<MonitorCsvRestartPlan> plans;
    plans.reserve(manager.points.size());
    for (std::size_t i = 0; i < manager.points.size(); ++i) {
        const std::string filename = monitor_filename(param, manager.points[i].id);
        plans.push_back(inspect_monitor_restart_file(param, var, filename));
        if (i == 0) continue;

        const bool existence_matches = plans[i].exists == plans[0].exists;
        const bool rows_match = !plans[i].exists ||
            plans[i].row_keys == plans[0].row_keys;
        if (!existence_matches || !rows_match) {
            monitor_csv_restart_error(
                filename, "does not have the same history as the other monitor points");
        }
    }

    // Open every point before truncating any of them. A permission failure on
    // one point therefore leaves every existing history byte-for-byte intact.
    for (std::size_t i = 0; i < manager.points.size(); ++i) {
        MonitorPointState& p = manager.points[i];
        const std::string filename = monitor_filename(param, p.id);
        p.fp = std::fopen(filename.c_str(), plans[i].exists ? "r+b" : "w+b");
        if (p.fp == nullptr) {
            monitor_csv_io_error(filename, "open for restart", EXIT_IO_OPEN);
        }
    }

    for (std::size_t i = 0; i < manager.points.size(); ++i) {
        MonitorPointState& p = manager.points[i];
        const std::string filename = monitor_filename(param, p.id);
        if (plans[i].exists) {
            if (fseeko(p.fp, 0, SEEK_END) != 0)
                monitor_csv_io_error(filename, "seek in", EXIT_IO_RW);
            const off_t file_size = ftello(p.fp);
            if (file_size < 0)
                monitor_csv_io_error(filename, "measure", EXIT_IO_RW);
            if (plans[i].keep_bytes < file_size &&
                ftruncate(fileno(p.fp), plans[i].keep_bytes) != 0) {
                monitor_csv_io_error(filename, "trim stale rows from", EXIT_IO_RW);
            }
        }
        else if (param.monitor.write_header && !write_csv_header(p.fp, param)) {
            monitor_csv_io_error(filename, "write", EXIT_IO_RW);
        }

        std::clearerr(p.fp);
        if (fseeko(p.fp, 0, SEEK_END) != 0)
            monitor_csv_io_error(filename, "seek in", EXIT_IO_RW);
        if (std::fflush(p.fp) != 0)
            monitor_csv_io_error(filename, "flush", EXIT_IO_RW);
    }

    if (!plans.empty() && plans[0].exists &&
        plans[0].has_checkpoint_row) {
        manager.last_written_step = var.steps;
    }
}

int get_material_index(const Variables& var, int e)
{
    if (e < 0 || e >= var.nelem || var.elemmarkers == nullptr) return -1;
    const int_vec& a = (*var.elemmarkers)[e];
    if (a.empty()) return -1;
    return dominant_material(var, e);
}

// A nodal field at the point: interpolated (particle) or at the nearest node (grid).
template <typename ValueAtNode>
double sample_nodal(const Param& param, const Variables& var, const MonitorPointState& p,
                    ValueAtNode value)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (param.monitor.point_type == monitor_point_grid)
        return p.node_id < 0 ? nan : value(p.node_id);
    if (p.elem < 0) return nan;
    ConstConnAccessor conn = (*var.connectivity)[p.elem];
    double v = 0.0;
    for (int k = 0; k < NODES_PER_ELEM; ++k) v += p.weight[k] * value(conn[k]);
    return v;
}

double nodal(const Param& param, const Variables& var, const MonitorPointState& p, int dim, const array_t* field)
{
    if (field == nullptr) return std::numeric_limits<double>::quiet_NaN();
    return sample_nodal(param, var, p, [field, dim](int n) { return (*field)[n][dim]; });
}

double nodal_scalar(const Param& param, const Variables& var, const MonitorPointState& p, const double_vec* field)
{
    if (field == nullptr) return std::numeric_limits<double>::quiet_NaN();
    return sample_nodal(param, var, p, [field](int n) { return (*field)[n]; });
}

double elem_scalar_or_nan(const Variables& var, int elem, const double_vec* field)
{
    if (field == nullptr || elem < 0 || elem >= var.nelem) return std::numeric_limits<double>::quiet_NaN();
    return (*field)[elem];
}

double elem_tensor_or_nan(const Variables& var, int elem, int comp, const tensor_t* field)
{
    if (field == nullptr || elem < 0 || elem >= var.nelem) return std::numeric_limits<double>::quiet_NaN();
    return (*field)[elem][comp];
}

void monitor_write_point_row(const Param& param,
                             const Variables& var,
                             const MonitorPointState& p,
                             int kind)
{
    std::FILE* fp = p.fp;
    if (fp == nullptr) return;

    bool first = true;
    csv_write_int(fp, var.steps, first);
    csv_write_double(fp, var.time, first);

    double q[NDIMS];
    current_position(var, p, q);
    for (int d = 0; d < NDIMS; ++d) csv_write_double(fp, q[d], first);

    csv_write_int(fp, p.node_id, first);
    csv_write_int(fp, p.elem_id, first);

    if (param.monitor.output_coord) {
        for (int d = 0; d < NDIMS; ++d) {
            csv_write_double(fp, nodal(param, var, p, d, var.coord), first);
        }
    }
    if (param.monitor.output_velocity) {
        for (int d = 0; d < NDIMS; ++d) {
            csv_write_double(fp, nodal(param, var, p, d, var.vel), first);
        }
    }
    if (param.monitor.output_force) {
        for (int d = 0; d < NDIMS; ++d) {
            csv_write_double(fp, nodal(param, var, p, d, var.force), first);
        }
    }
    if (param.monitor.output_temperature) {
        csv_write_double(fp, nodal_scalar(param, var, p, var.temperature), first);
    }
    if (param.monitor.output_pore_pressure) {
        csv_write_double(fp, nodal_scalar(param, var, p, var.ppressure), first);
    }
    if (param.monitor.output_bcflag) {
        int bc = -1;
        if (var.bcflag != nullptr && p.node_id >= 0 && p.node_id < var.nnode) {
            bc = static_cast<int>((*var.bcflag)[p.node_id]);
        }
        csv_write_int(fp, bc, first);
    }

    if (param.monitor.output_stress) {
        for (int c = 0; c < NSTR; ++c) {
            csv_write_double(fp, elem_tensor_or_nan(var, p.elem_id, c, var.stress), first);
        }
    }
    if (param.monitor.output_strain) {
        for (int c = 0; c < NSTR; ++c) {
            csv_write_double(fp, elem_tensor_or_nan(var, p.elem_id, c, var.strain), first);
        }
    }
    if (param.monitor.output_strain_rate) {
        for (int c = 0; c < NSTR; ++c) {
            csv_write_double(fp, elem_tensor_or_nan(var, p.elem_id, c, var.strain_rate), first);
        }
    }
    if (param.monitor.output_plastic_strain) {
        csv_write_double(fp, elem_scalar_or_nan(var, p.elem_id, var.plstrain), first);
    }
    if (param.monitor.output_plastic_strain_rate) {
        csv_write_double(fp, elem_scalar_or_nan(var, p.elem_id, var.delta_plstrain), first);
    }
    if (param.monitor.output_radiogenic_source) {
        csv_write_double(fp, elem_scalar_or_nan(var, p.elem_id, var.radiogenic_source), first);
    }
    if (param.monitor.output_density) {
        double val = std::numeric_limits<double>::quiet_NaN();
        if (p.elem_id >= 0 && p.elem_id < var.nelem && var.mat != nullptr) {
            val = var.mat->rho(p.elem_id);
        }
        csv_write_double(fp, val, first);
    }
    if (param.monitor.output_mesh_quality) {
        double val = std::numeric_limits<double>::quiet_NaN();
        if (p.elem_id >= 0 && p.elem_id < var.nelem &&
            var.coord != nullptr && var.connectivity != nullptr && var.volume != nullptr) {
            val = elem_quality(*var.coord, *var.connectivity, *var.volume, p.elem_id);
        }
        csv_write_double(fp, val, first);
    }
    if (param.monitor.output_viscosity) {
        double val = std::numeric_limits<double>::quiet_NaN();
        if (p.elem_id >= 0 && p.elem_id < var.nelem && var.mat != nullptr) {
            val = var.mat->visc(p.elem_id);
        }
        csv_write_double(fp, val, first);
    }
    if (param.monitor.output_material) {
        csv_write_int(fp, get_material_index(var, p.elem_id), first);
    }
    if (param.monitor.output_dynamic_friction) {
        csv_write_double(fp, elem_scalar_or_nan(var, p.elem_id, var.dyn_fric_coeff), first);
    }
    if (param.monitor.output_state_variable) {
        csv_write_double(fp, elem_scalar_or_nan(var, p.elem_id, var.state_variable), first);
    }
    csv_write_int(fp,kind,first);

    std::fputc('\n', fp);
    std::fflush(fp);
}

void monitor_write_all_points(const Param& param, const Variables& var, MonitorManager& manager,
                              int kind = monitor_row_regular)
{
#ifdef USEMPI
    // The ranks hold the current mesh. Points are located on current
    // coordinates; then only the nodes and elements the rows read are gathered.
    if (var.mpi) var.mpi->geometry(var);
#endif
    for (std::size_t i = 0; i < manager.points.size(); ++i)
        bind(param, var, manager.points[i]);
#ifdef USEMPI
    if (var.mpi) {
        int_vec nodes;
        int_vec elements;
        for (const auto& p : manager.points) {
            if (p.node_id >= 0) nodes.push_back(p.node_id);
            for (int elem : {p.elem, p.elem_id}) {
                if (elem < 0) continue;
                elements.push_back(elem);
                for (int j = 0; j < NODES_PER_ELEM; ++j)
                    nodes.push_back((*var.connectivity)[elem][j]);
            }
        }
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
        std::sort(elements.begin(), elements.end());
        elements.erase(std::unique(elements.begin(), elements.end()), elements.end());
        var.mpi->sample(var, nodes, elements);
    }
#endif
    for (std::size_t i = 0; i < manager.points.size(); ++i)
        monitor_write_point_row(param, var, manager.points[i], kind);
}


// ---- on-screen status line ---------------------------------------------------------

enum InfoField {
    IF_STEP,
    IF_TIME,
    IF_DT,
    IF_VMAX,
    IF_VMAX_MAX,
    IF_DT_MIN,
    IF_MIN_Q,
    IF_NELEM,
    IF_NNODE,
    IF_NREMESH,
    IF_FRAME,
    IF_WT,
    IF_SPS,
    IF_ETA,
    IF_DT_CF,
    IF_CF_NSUB,
    IF_CF_NSUB_MAX,
    IF_CF_NYIELD,
    IF_CF_NHOLD,
    IF_CF_NCAVIT,
    IF_CF_AA_ITERS_MEAN,
    IF_CF_AA_ITERS_MAX,
    IF_CF_AA_FALLBACK,
    IF_CF_AA_FB_M
};

// A field whose subsystem is off is dropped with a warning rather than printed as a
// meaningless constant.
enum InfoGate {
    GATE_NONE,
    GATE_CF
};

struct InfoFieldSpec {
    const char* name;
    InfoField   id;
    InfoGate    gate;
};

// THE catalog. Adding a screen field = one row here plus one case in emit_field();
// the help text, the error message and the parser all read this table. The printed key
// is the catalog name, so a screen line greps by the same string the cfg uses -- except
// 'step', which prints 'Step' to keep the line's established format.
const InfoFieldSpec kInfoFields[] = {
    {"step",       IF_STEP,       GATE_NONE},
    {"time",       IF_TIME,       GATE_NONE},
    {"dt",         IF_DT,         GATE_NONE},
    {"vmax",       IF_VMAX,       GATE_NONE},
    {"vmax_max",   IF_VMAX_MAX,   GATE_NONE},
    {"dt_min",     IF_DT_MIN,     GATE_NONE},
    {"min_q",      IF_MIN_Q,      GATE_NONE},
    {"nelem",      IF_NELEM,      GATE_NONE},
    {"nnode",      IF_NNODE,      GATE_NONE},
    {"nremesh",    IF_NREMESH,    GATE_NONE},
    {"frame",      IF_FRAME,      GATE_NONE},
    {"wt",         IF_WT,         GATE_NONE},
    {"sps",        IF_SPS,        GATE_NONE},
    {"eta",        IF_ETA,        GATE_NONE},
    {"dt_compaction",     IF_DT_CF,     GATE_CF},
    {"compaction_nsub",   IF_CF_NSUB,   GATE_CF},
    {"compaction_nsub_max", IF_CF_NSUB_MAX, GATE_CF},
    {"compaction_nyield", IF_CF_NYIELD, GATE_CF},
    {"compaction_nhold",  IF_CF_NHOLD,  GATE_CF},
    {"compaction_ncavit", IF_CF_NCAVIT, GATE_CF},
    {"compaction_aa_iters_mean", IF_CF_AA_ITERS_MEAN, GATE_CF},
    {"compaction_aa_iters_max",  IF_CF_AA_ITERS_MAX,  GATE_CF},
    {"compaction_aa_fallback",   IF_CF_AA_FALLBACK,   GATE_CF},
    {"compaction_aa_fb_m",       IF_CF_AA_FB_M,       GATE_CF},
};
const std::size_t kNumInfoFields = std::size(kInfoFields);

// One field's rendered text. The widest today is 24 chars ("dt_cf = 1.65119e-01 yr");
// 96 leaves room for a long name plus a %.5e value and a unit, and emit_field dies rather
// than truncate if a future field outgrows it. The line itself is a std::string, so there
// is no whole-line bound to keep in step with the catalog.
const std::size_t kChunkMax = 96;

const char* kLinePrefix = "              ";

// Called from validate_parameters, so a gate may read only values Boost has already bound
// and notify()'d. Fields filled LATER in validate_parameters (p.mat.rheol_type,
// p.ic.porosity_blob_background_mat, ...) are still unset here -- gate on the cfg string, or
// move the call.
bool gate_is_on(InfoGate g, const Param& param)
{
    switch (g) {
    case GATE_NONE: return true;
    case GATE_CF:  return param.control.is_compaction_flow();
    }
    return true;
}

const char* gate_reason(InfoGate g)
{
    switch (g) {
    case GATE_NONE: return "";
    case GATE_CF:  return "control.porosity_evolution_option != 3";
    }
    return "";
}

// '[a, b, c]' -> tokens, whitespace-insensitive, trailing comma tolerated (the grammar
// read_numbers() already accepts). '[]' is a legal empty list. Returns 0 on success.
int read_names(const std::string& str, std::vector<std::string>& out)
{
    const std::size_t open = str.find_first_not_of(" \t");
    const std::size_t close = str.find_last_not_of(" \t");
    if (open == std::string::npos || str[open] != '[' || str[close] != ']' || close <= open)
        return 1;

    std::string tok;
    for (std::size_t i = open + 1; i <= close; ++i) {
        const char c = str[i];
        if (c == ',' || i == close) {
            const std::size_t b = tok.find_first_not_of(" \t");
            if (b == std::string::npos) {
                // An empty slot before a ',' is a hole ('[a,,b]', '[,a]'); before the
                // closing ']' it is the empty list or a trailing comma, both legal.
                if (c == ',') return 1;
            } else {
                out.push_back(tok.substr(b, tok.find_last_not_of(" \t") - b + 1));
            }
            tok.clear();
        } else {
            tok += c;
        }
    }
    return 0;
}

double window_wall_seconds(const Variables& var, int64_t now_ns)
{
    return (now_ns - var.info_display_window.wall_ns) * 1e-9;
}

// Nanoseconds until the run's own stopping condition, extrapolating the rate measured over
// this display window; -1 = cannot say. The time loop stops on EITHER limit, so take the
// nearer estimate. Honest caveat: this is a linear extrapolation, so under a declining dt
// it reads optimistic -- it is not an integral of the dt trend. sps, next to it, is exact.
int64_t window_eta_ns(const Param& param, const Variables& var, int64_t now_ns)
{
    const double wall = window_wall_seconds(var, now_ns);
    if (wall <= 0.0) return -1;

    double best = -1.0;   // seconds

    const double dtime = var.time - var.info_display_window.time;
    if (param.sim.max_time_in_yr < std::numeric_limits<double>::max() && dtime > 0.0) {
        const double left = param.sim.max_time_in_yr * YEAR2SEC - var.time;
        if (left > 0.0) best = left / (dtime / wall);
    }

    const int dsteps = var.steps - var.info_display_window.step;
    if (param.sim.max_steps < std::numeric_limits<int>::max() && dsteps > 0) {
        const double left = param.sim.max_steps - var.steps;
        if (left > 0.0) {
            const double e = left / (dsteps / wall);
            if (best < 0.0 || e < best) best = e;
        }
    }

    if (best < 0.0) return -1;
    // int64_t nanoseconds run out at ~292 yr, and the cast past that is undefined (it
    // saturates to INT64_MAX on arm64 and wraps to INT64_MIN on x86-64). An eta that long
    // is reachable here -- max_time_in_yr = 4e5 at a small dt is under 1 step/s -- and
    // is not worth printing. The negated form also rejects inf and NaN.
    if (! (best < static_cast<double>(std::numeric_limits<int64_t>::max()) * 1e-9))
        return -1;
    return static_cast<int64_t>(best * 1e9);
}

// The whole line is sampled AFTER the quality check, so on a step that remeshed (a quality
// failure, or ic.has_initial_remeshing) dt, dt_cf, nelem, nnode and nremesh are the
// POST-remesh values, while the .info/.compaction row for that frame was written before it. Both
// are right at their own sampling point; do not read a mismatch there as an error.
//
// false = this field skips itself on this line (min_q outside a moving-mesh quality check,
// dt_cf when nothing percolates).
bool emit_field(char* buf, std::size_t n, InfoField id, const Param& param,
                const Variables& var, const InfoDisplayContext& ctx, int64_t now_ns)
{
    int written = 0;
    buf[0] = '\0';   // an id with no case below renders empty instead of reading garbage
    switch (id) {
    case IF_STEP:
        written = std::snprintf(buf, n, "Step = %d", var.steps);
        break;
    case IF_TIME:
        written = std::snprintf(buf, n, "time = %.5e yr", var.time / YEAR2SEC);
        break;
    case IF_DT:
        written = std::snprintf(buf, n, "dt = %.5e yr", var.dt / YEAR2SEC);
        break;
    case IF_VMAX:
        written = std::snprintf(buf, n, "vmax = %.5e m/s", var.max_global_vel_mag);
        break;
    case IF_VMAX_MAX:
        written = std::snprintf(buf, n, "vmax_max = %.5e m/s", var.info_display_window.vmax_max);
        break;
    case IF_DT_MIN:
        written = std::snprintf(buf, n, "dt_min = %.5e yr",
                                var.info_display_window.dt_min / YEAR2SEC);
        break;
    case IF_MIN_Q:
        if (! (param.control.has_moving_mesh && ctx.min_quality < 1.0)) return false;
        written = std::snprintf(buf, n, "min_q = %.4f", ctx.min_quality);
        break;
    case IF_NELEM:
        written = std::snprintf(buf, n, "nelem = %d", var.nelem);
        break;
    case IF_NNODE:
        written = std::snprintf(buf, n, "nnode = %d", var.nnode);
        break;
    case IF_NREMESH:
        // Counts this PROCESS, not the model history: nremesh is zeroed at startup and
        // never checkpointed, so a restarted run begins again at 0.
        written = std::snprintf(buf, n, "nremesh = %d", var.nremesh);
        break;
    case IF_FRAME:
        written = std::snprintf(buf, n, "frame = %d", ctx.frame);
        break;
    case IF_DT_CF:
        // DBL_MAX means no element percolates, so the pf row imposes no CFL limit at all
        // -- a state, not a number (dynearthsol.cxx tests for it the same way). Printing
        // it raw reads as 'dt_cf = 5.69667e+300 yr'.
        if (var.dt_cf >= std::numeric_limits<double>::max()) return false;
        written = std::snprintf(buf, n, "dt_compaction = %.5e yr", var.dt_cf / YEAR2SEC);
        break;
    case IF_CF_NSUB:
        written = std::snprintf(buf, n, "compaction_nsub = %d", var.cf_nsub);
        break;
    case IF_CF_NSUB_MAX:
        written = std::snprintf(buf, n, "compaction_nsub_max = %d",
                                var.info_display_window.cf_nsub_max);
        break;
    case IF_CF_NYIELD:
        written = std::snprintf(buf, n, "compaction_nyield = %d", var.cf_nyield);
        break;
    case IF_CF_NHOLD:
        written = std::snprintf(buf, n, "compaction_nhold = %d", var.cf_nhold);
        break;
    case IF_CF_NCAVIT:
        written = std::snprintf(buf, n, "compaction_ncavit = %d", var.cf_ncavit);
        break;
    // The Anderson fields cover the window since the previous line, as differences of the running
    // totals; a mean is '--' when its denominator is 0 (the Picard solver, or no failed solve).
    case IF_CF_AA_ITERS_MEAN: {
        const InfoDisplayWindow& w = var.info_display_window;
        const int64_t ns = var.cf_aa_solves_total - w.aa_solves0;
        if (ns > 0)
            written = std::snprintf(buf, n, "compaction_aa_iters_mean = %.1f",
                                    double(var.cf_aa_iters_total - w.aa_iters0) / ns);
        else
            written = std::snprintf(buf, n, "compaction_aa_iters_mean = --");
        break;
    }
    case IF_CF_AA_ITERS_MAX:
        written = std::snprintf(buf, n, "compaction_aa_iters_max = %d", var.info_display_window.cf_aa_iters_max);
        break;
    case IF_CF_AA_FALLBACK:
        written = std::snprintf(buf, n, "compaction_aa_fallback = %lld",
                                (long long)(var.cf_aa_fallback_total - var.info_display_window.aa_fallback0));
        break;
    case IF_CF_AA_FB_M: {
        const InfoDisplayWindow& w = var.info_display_window;
        const int64_t nf = var.cf_aa_fallback_total - w.aa_fallback0;
        if (nf > 0)
            written = std::snprintf(buf, n, "compaction_aa_fb_m = %.1f",
                                    double(var.cf_aa_fb_substeps_total - w.aa_fb_substeps0) / nf);
        else
            written = std::snprintf(buf, n, "compaction_aa_fb_m = --");
        break;
    }
    case IF_WT: {
        char t[32];
        format_time_ns(t, sizeof(t), now_ns - var.func_time.start_time);
        written = std::snprintf(buf, n, "wt = %s", t);
        break;
    }
    case IF_SPS: {
        const double wall = window_wall_seconds(var, now_ns);
        if (wall <= 0.0) return false;
        written = std::snprintf(buf, n, "sps = %.3g step/s",
                                (var.steps - var.info_display_window.step) / wall);
        break;
    }
    case IF_ETA: {
        const int64_t eta_ns = window_eta_ns(param, var, now_ns);
        if (eta_ns < 0) {
            written = std::snprintf(buf, n, "eta = --:--:--");
        } else {
            char t[32];
            format_time_ns(t, sizeof(t), eta_ns);
            written = std::snprintf(buf, n, "eta = %s", t);
        }
        break;
    }
    }
    if (written < 0 || written >= static_cast<int>(n))
        die(EXIT_INTERNAL_ASSERT, "a status field overflows kChunkMax; raise it");
    return true;
}

} // namespace

void monitor_initialize(const Param& param, Variables& var, const MonitorCheckpoint& saved)
{
    monitor_finalize();
    if (!param.monitor.enabled) return;

    const double_vec& positions = saved.positions;
    const int_vec& elements = saved.elements;
    const double_vec& weights = saved.weights;
    if (std::any_of(positions.begin(), positions.end(), [](double v) { return !std::isfinite(v); }))
        die(EXIT_IO_RESTART,"Invalid monitor checkpoint positions.");
    if (std::any_of(elements.begin(), elements.end(), [&var](int e) { return e < -1 || e >= var.nelem; }))
        die(EXIT_IO_RESTART,"Invalid monitor checkpoint element.");
    if (std::any_of(weights.begin(), weights.end(), [](double w) { return !std::isfinite(w); }))
        die(EXIT_IO_RESTART,"Invalid monitor checkpoint weight.");
    const bool resume = !positions.empty();
    g_monitor.points.resize(param.monitor.num_points);
    for (int i = 0; i < param.monitor.num_points; ++i) {
        MonitorPointState& p = g_monitor.points[i];
        p.id = i;
        // A restart continues the material point where the checkpoint left it.
        if (resume) {
            for (int d = 0; d < NDIMS; ++d)
                p.position[d] = positions[i*NDIMS + d];
            p.elem = elements[i];
            for (int k = 0; k < NODES_PER_ELEM; ++k)
                p.weight[k] = weights[i*NODES_PER_ELEM+k];
        }
        else {
            p.position[0] = param.monitor.points_x[i];
#ifdef THREED
            p.position[1] = param.monitor.points_y[i];
#endif
            p.position[NDIMS-1] = param.monitor.points_z[i];
        }
    }
    if (!resume) {
        Barycentric_transformation bary(*var.coord,*var.connectivity,*var.volume);
        #pragma acc wait
        for (MonitorPointState& p : g_monitor.points) locate(var,bary,p.position,p);
    }

    if (param.sim.is_restarting)
        open_monitor_files_restart(param, var, g_monitor);
    else
        open_monitor_files_fresh(param, g_monitor);
    g_monitor.initialized = true;

    // A fresh history always starts at t=0 regardless of step_interval.  A
    // frame-0 restart keeps the validated row that is already on disk.
    if (var.steps == 0 && std::fabs(var.time) <= 1e-30 &&
        g_monitor.last_written_step != var.steps) {
        monitor_write_all_points(param, var, g_monitor);
        g_monitor.last_written_step = var.steps;
    } else if (g_monitor.last_written_step != var.steps) {
        g_monitor.last_written_step = std::numeric_limits<int>::min();
    }
}

void monitor_write_if_due(const Param& param, Variables& var)
{
    if (!param.monitor.enabled || !g_monitor.initialized) return;
    if (param.monitor.step_interval <= 0) return;
    if (var.steps % param.monitor.step_interval != 0) return;
    if (g_monitor.last_written_step == var.steps) return;

    monitor_write_all_points(param, var, g_monitor);
    g_monitor.last_written_step = var.steps;
}

void monitor_before_remesh(const Param& param, Variables& var)
{
    if (!param.monitor.enabled || !g_monitor.initialized) return;
#ifdef USEMPI
    // The rows and positions read the whole mesh, which only the root holds.
    if (var.mpi) var.mpi->collect(var);
#endif
    // A regular row of this step already records the state before the remesh.
    if (g_monitor.last_written_step != var.steps)
        monitor_write_all_points(param, var, g_monitor, monitor_row_before_remesh);
    for (MonitorPointState& p : g_monitor.points)
        current_position(var, p, p.position);
}

void monitor_remesh_update(const Param& param, Variables& var)
{
    if (!param.monitor.enabled || !g_monitor.initialized) return;
    Barycentric_transformation bary(*var.coord,*var.connectivity,*var.volume);
    #pragma acc wait
    for (MonitorPointState& p : g_monitor.points)
        locate(var,bary,p.position,p);
    if (param.monitor.remesh_output == monitor_remesh_both)
        monitor_write_all_points(param, var, g_monitor, monitor_row_after_remesh);
}

MonitorCheckpoint monitor_checkpoint(const Param& param, const Variables& var)
{
    MonitorCheckpoint saved;
    if (!param.monitor.enabled || !g_monitor.initialized) return saved;
    const std::size_t count = g_monitor.points.size();
    saved.positions.resize(count*NDIMS);
    saved.elements.resize(count);
    saved.weights.assign(count*NODES_PER_ELEM,0);
    for (std::size_t i = 0; i < count; ++i) {
        const MonitorPointState& p = g_monitor.points[i];
        current_position(var,p,&saved.positions[i*NDIMS]);
        saved.elements[i] = p.elem;
        if (p.elem >= 0)
            for (int k = 0; k < NODES_PER_ELEM; ++k) saved.weights[i*NODES_PER_ELEM+k] = p.weight[k];
    }
    return saved;
}

void monitor_finalize()
{
    for (std::size_t i = 0; i < g_monitor.points.size(); ++i) {
        if (g_monitor.points[i].fp != nullptr) {
            std::fclose(g_monitor.points[i].fp);
            g_monitor.points[i].fp = nullptr;
        }
    }
    g_monitor.points.clear();
    g_monitor.last_written_step = std::numeric_limits<int>::min();
    g_monitor.initialized = false;
}


// ---- on-screen status line -----------------------------------------------------------

std::string info_display_catalog()
{
    std::string s;
    for (std::size_t i = 0; i < kNumInfoFields; ++i) {
        if (i) s += ", ";
        s += kInfoFields[i].name;
    }
    return s;
}


void info_display_parse(const std::string& spec, const Param& param, std::vector<int>& ids)
{
    std::vector<std::string> names;
    if (read_names(spec, names)) {
        die_error(EXIT_CONFIG_VALUE, "incorrect format for sim.info_display_fields,\n", "       must be "
                  "'[name, name, ...]' or '[]'");
    }
    ids.clear();
    for (std::size_t i = 0; i < names.size(); ++i) {
        std::size_t f = 0;
        for (; f < kNumInfoFields; ++f)
            if (names[i] == kInfoFields[f].name) break;
        if (f == kNumInfoFields) {
            die_error(EXIT_CONFIG_VALUE, "sim.info_display_fields: unknown field '", names[i],
                      "'.\n       Available: ", info_display_catalog());
        }
        // In the catalog but its subsystem is off: warn and drop, so one cfg fragment
        // can be shared between runs that do and do not enable that subsystem.
        if (! gate_is_on(kInfoFields[f].gate, param)) {
            std::cerr << "Warning: sim.info_display_fields: '" << names[i]
                      << "' dropped -- " << gate_reason(kInfoFields[f].gate) << ".\n";
            continue;
        }
        ids.push_back(static_cast<int>(kInfoFields[f].id));
    }
}


// NOT all at the same resolution. var.dt and var.cf_nsub are current every step, so
// dt_min and cf_nsub_max are true per-step extremes, and cf_aa_iters_max a true per-solve one.
// var.max_global_vel_mag is written only by compute_dt, which the main loop calls every
// slow_updates_interval (10) steps plus once per remesh -- so vmax_max is a max over every
// tenth step and cannot see a spike shorter than that.
void info_display_accumulate(Variables& var)
{
    InfoDisplayWindow& w = var.info_display_window;
    if (var.max_global_vel_mag > w.vmax_max) w.vmax_max = var.max_global_vel_mag;
    if (var.dt < w.dt_min)                   w.dt_min = var.dt;
    if (var.cf_nsub > w.cf_nsub_max)       w.cf_nsub_max = var.cf_nsub;
    if (var.cf_aa_iters_pending_max > w.cf_aa_iters_max) w.cf_aa_iters_max = var.cf_aa_iters_pending_max;
    var.cf_aa_iters_pending_max = 0;        // folded: the status line is its only consumer
}


void info_display_window_reset(Variables& var, int64_t now_ns)
{
    InfoDisplayWindow& w = var.info_display_window;
    w.wall_ns = now_ns;
    w.step = var.steps;
    w.time = var.time;
    // Neutral extremes, NOT the closing sample: seeding from the current state would carry
    // a spike that landed ON a display step into the next window as well, reporting it on
    // two lines. info_display_line folds the current step in before rendering, so a printed
    // dt_min is never the DBL_MAX seed.
    w.vmax_max = 0.0;
    w.dt_min = std::numeric_limits<double>::max();
    w.cf_nsub_max = 0;
    w.cf_aa_iters_max = 0;
    w.aa_iters0 = var.cf_aa_iters_total;
    w.aa_solves0 = var.cf_aa_solves_total;
    w.aa_fallback0 = var.cf_aa_fallback_total;
    w.aa_fb_substeps0 = var.cf_aa_fb_substeps_total;
}


void info_display_line(const Param& param, Variables& var,
                       const InfoDisplayContext& ctx)
{
    const int64_t now_ns = get_nanoseconds();

    // Fold this step in before rendering. The per-step hook runs before the quality check,
    // so on a remesh step remesh()'s dt refresh would otherwise be missing here while the
    // instantaneous dt field already shows it -- and dt_min could print above dt.
    info_display_accumulate(var);

    // Each field renders into its own buffer, so no field's format can leak into the
    // next through the stream state.
    std::string line;
    bool first = true;

    for (std::size_t i = 0; i < param.sim.info_display_field_ids.size(); ++i) {
        char chunk[kChunkMax];
        if (! emit_field(chunk, sizeof(chunk),
                         static_cast<InfoField>(param.sim.info_display_field_ids[i]),
                         param, var, ctx, now_ns))
            continue;
        if (first) line = kLinePrefix;
        else       line += ", ";
        line += chunk;
        first = false;
    }

    // Every field skipped itself (or the list is empty): print nothing, not a bare indent.
    if (! first) std::cout << line << "\n";

    info_display_window_reset(var, now_ns);
}
