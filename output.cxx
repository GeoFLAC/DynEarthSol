#include <algorithm>  // For std::max_element
#include <cmath>
#include <cstdio>
#include <cstdlib>   // For realpath, std::free
#include <iterator>  // For std::distance
#include <iostream>

#include "constants.hpp"
#include "parameters.hpp"
#include "binaryio.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "markerset.hpp"
#include "matprops.hpp"
#include "monitor.hpp"
#include "output.hpp"
#include "mpi_simulation.hpp"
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

}

Output::Output(const Param& param, const BuildInfo& build, const CpuInfo& cpu,
               const DeviceInfo& dev, const Manifest& manifest, int64_t start_time,
               int start_frame) :
    modelname(param.sim.modelname),
    param_(param),
    restart_from(param.sim.is_restarting
                 ? param.sim.restarting_from_modelname + ":"
                   + std::to_string(param.sim.restarting_from_frame)
                 : std::string("no")),
    build(build),
    cpu(cpu),
    dev(dev),
    manifest(manifest),
    peak_rss_gib(0),
    start_time(start_time),
    // A one-step window IS the instantaneous field, and average_fields() opens a
    // window on steps % interval == 1, which never happens for an interval of 1:
    // the averaged buffers would stay empty and be written as zero-length arrays.
    is_averaged(param.sim.is_outputting_averaged_fields &&
                param.mesh.quality_check_step_interval > 1),
    average_interval(param.mesh.quality_check_step_interval),
    has_marker_output(param.sim.has_marker_output),
    hdf5_compression_level(param.sim.hdf5_compression_level),
    // Only a first frame that overwrites the parent frame the restart read is backed up.
    may_overwrite_(param.sim.is_restarting
        && model_location(param.sim.modelname)
           == model_location(param.sim.restarting_from_modelname)),
    start_frame_(start_frame),
    frame(start_frame),
    time0(0)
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

    // The record goes out with the first .info row, so .manifest and .info change together.
    if (frame == start_frame_)
        write_manifest(param_, manifest);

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
            std::fclose(w);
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
        std::cerr << "Error: failed writing to file '" << filename << "'\n";
        std::cerr << "\tbuffer written:\n";
        std::cerr << buffer << '\n';
        die(EXIT_IO_RW);
    }

    std::fclose(f);
}


namespace {

// s1 and s3 of one element: the most compressive and the most tensile principal vector of
// the deviatoric stress, each scaled by its principal value.
template <typename T>
void principal_stress(T s, double s1[VTK_VECTOR_SIZE], double s3[VTK_VECTOR_SIZE])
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
    const double theta = 0.5 * std::atan2(2*s[2], s[0] - s[1]);
    // The tensor is tension-positive in the mesh's x-z frame, z upward. theta is the angle
    // from +x toward +z of the most tensile axis, (cos, sin); the most compressive axis is
    // at a right angle to it. Simple shear with the top moving in +x (sxz > 0) stretches
    // along (1, 1).
    s1[0] = mag * std::sin(theta);  s1[1] = -mag * std::cos(theta);  s1[NDIMS] = 0;
    s3[0] = mag * std::cos(theta);  s3[1] = mag * std::sin(theta);   s3[NDIMS] = 0;
#endif
}

// 2vtk.py's estimate of the temperature above a linear mantle-rock solidus, with 2vtk.py's
// constants, so that 2vtk.py -o gives the same field. Known limit: 2vtk.py gives no reference
// for the solidus, the adiabat or the pressure's gravity and density, and the pressure ignores
// control.gravity and the column's real density. material: the element's most abundant
// marker material.
void write_melting(HDF5Output& bin, const Param& param, const Variables& var, const double_vec& material)
{
    const double celsius = 273;             // K
    const double adiabat = 3e-4;            // K/m
    const double solidus_surface = 1120;    // C
    const double solidus_slope = 680 / 7e9; // K/Pa
    const double gravity = 9.8;             // m/s^2
    const double density = 2900;            // kg/m^3
    const double not_melting = -1000;       // the value of the materials that do not melt
    const int num_melting_materials = 2;

    SurfaceTopo topo;
    topo.build(param, var, /*elev_only=*/true);

    double_vec melting(var.nelem, not_melting);
    for (int e = 0; e < var.nelem; ++e) {
        if (material[e] >= num_melting_materials) continue;
        ConstConnAccessor conn = (*var.connectivity)[e];
        double center[NDIMS] = {0};
        double temperature = 0;
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            for (int d = 0; d < NDIMS; ++d) center[d] += (*var.coord)[conn[i]][d] / NODES_PER_ELEM;
            temperature += (*var.temperature)[conn[i]] / NODES_PER_ELEM;
        }
        const double depth = topo.elev(center) - center[NDIMS-1];
        const double pressure = depth * gravity * density;
        melting[e] = (temperature - celsius + adiabat * depth)
            - (solidus_surface + solidus_slope * pressure);
    }
    bin.write_array(melting, "melting", melting.size());
}

// The conductive heat flux of each element, -k grad(T).
void write_heat_flux(HDF5Output& bin, const Variables& var)
{
    Array2D<double,VTK_VECTOR_SIZE> flux(var.nelem);
    for (int e = 0; e < var.nelem; ++e) {
        // 2D: (x, z, 0), as the velocity
        for (int d = NDIMS; d < VTK_VECTOR_SIZE; ++d) flux[e][d] = 0;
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
    bin.write_array(flux, "heat flux", flux.size());
}

// The groups of fields that sim.derived_fields lists. strain_rate and stress are the tensors
// the frame holds: averaged ones are empty in a frame with no averaging window, which then
// has none of their fields. material: the element's most abundant marker material.
void write_derived_fields(HDF5Output& bin, const Param& param, const Variables& var,
                          const tensor_t& strain_rate, const tensor_t& stress,
                          const double_vec& material)
{
    const unsigned selected = param.sim.derived_fields;

    if (selected & derived_initial_position) {
        double_vec x(var.nnode);
        for (int d = 0; d < NDIMS; ++d) {
            for (int n = 0; n < var.nnode; ++n) x[n] = (*var.coord0)[n][d];
            bin.write_array(x, d == NDIMS-1 ? "horizon" : d == 0 ? "location_x" : "location_y", x.size());
        }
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

    if (strain_rate.size() != stress.size())
        die(EXIT_INTERNAL_ASSERT, "The frame's strain rate and stress differ in size.");
    const bool has_tensors = stress.size() > 0;

    if (selected & derived_invariants) {
        bin.write_array(first(*var.strain), "strain I", var.strain->size());
        bin.write_array(second(*var.strain), "strain II", var.strain->size());
    }
    if ((selected & derived_invariants) && has_tensors) {
        // Keeps the logarithm and the viscosity finite where the strain rate is zero; 2vtk.py's value.
        const double tiny_strain_rate = 1e-45;
        const double_vec rate = second(strain_rate), tau = second(stress);
        double_vec a(rate.size());
        for (std::size_t e = 0; e < a.size(); ++e) a[e] = std::log10(rate[e] + tiny_strain_rate);
        bin.write_array(a, "strain-rate II log10", a.size());
        bin.write_array(first(stress), "stress I", stress.size());
        bin.write_array(tau, "stress II", tau.size());
        for (std::size_t e = 0; e < a.size(); ++e) a[e] = tau[e] / (rate[e] + tiny_strain_rate);
        bin.write_array(a, "effective viscosity", a.size());
    }

    if (selected & derived_tensor_components) {
#ifdef THREED
        const char* const component_names[NSTR] = {"XX", "YY", "ZZ", "XY", "XZ", "YZ"};
#else
        const char* const component_names[NSTR] = {"XX", "ZZ", "XZ"};
#endif
        const auto components = [&bin, &component_names](const tensor_t& t, const std::string& name) {
            double_vec a(t.size());
            for (int c = 0; c < NSTR; ++c) {
                for (std::size_t e = 0; e < a.size(); ++e) a[e] = t[e][c];
                bin.write_array(a, (name + ' ' + component_names[c]).c_str(), a.size());
            }
        };
        components(*var.strain, "strain");
        if (has_tensors) {
            components(strain_rate, "strain-rate");
            components(stress, "stress");
        }
    }

    if ((selected & derived_principal_stress) && has_tensors) {
        Array2D<double,VTK_VECTOR_SIZE> s1(stress.size()), s3(stress.size());
        for (std::size_t e = 0; e < std::size_t(stress.size()); ++e) {
            double a[VTK_VECTOR_SIZE], b[VTK_VECTOR_SIZE];
            principal_stress(stress[e], a, b);
            for (int d = 0; d < VTK_VECTOR_SIZE; ++d) { s1[e][d] = a[d]; s3[e][d] = b[d]; }
        }
        bin.write_array(s1, "s1", s1.size());
        bin.write_array(s3, "s3", s3.size());
    }

    if (selected & derived_heat_flux) write_heat_flux(bin, var);
    if (selected & derived_melting) write_melting(bin, param, var, material);
}

} // anonymous namespace


void Output::_write(const Variables& var, bool is_checkpoint, bool disable_averaging,
                    CheckpointStage stage)
{
#ifdef USEMPI
    if (var.mpi) var.mpi->collect(var, is_averaged && !disable_averaging);
#endif
    PROFILE_RANGE(__FUNCTION__);
    run_time_ns = get_nanoseconds() - start_time;

    double dt = var.dt;
    double inv_dt = 0; // only used when is_averaged
    if (!disable_averaging && is_averaged) {
        // time0 is the time after the window's first step: the span holds the
        // average_interval - 1 steps after it.
        dt = (var.time - time0) / (average_interval - 1);
        inv_dt = 1.0 / (var.time - time0);
    }

    char filename[256];
    std::snprintf(filename, 255, "%s.save.%06d.vtkhdf", modelname.c_str(), frame);
    HDF5Output bin(filename, hdf5_compression_level,
                   may_overwrite_ && (frame == start_frame_));

    bin.write_block_metadata(var, "grid");
    bin.write_fieldData(var.time/YEAR2SEC, "time_yr");
    bin.write_fieldData(var.steps, "steps");
    bin.write_fieldData(double(run_time_ns) * 1e-9, "walltime_sec");

    bin.write_run_provenance(build, cpu, dev, restart_from, peak_rss_gib);

    bin.write_scalar(var.time, "time_sec");
    bin.write_scalar(dt, "dt_sec");
    bin.write_scalar(var.nseg, "nseg");

    bin.write_nodal_vec_array(*var.vel, "velocity", var.vel->size());
    if (!disable_averaging && is_averaged) {
        // average_velocity = displacement / delta_t
        double *c0 = coord0.data();
        const double *c = var.coord->data();
        for (int i=0; i<coord0.num_elements(); ++i) {
            c0[i] = (c[i] - c0[i]) * inv_dt;
        }
        bin.write_nodal_vec_array(coord0, "velocity averaged", coord0.size());
    }
    
    bin.write_array(*var.temperature, "temperature", var.temperature->size());
    bin.write_array(*var.ppressure, "pore pressure", var.ppressure->size());
    bin.write_array(*var.radiogenic_source, "radiogenic source", var.radiogenic_source->size());

    bin.write_array(*var.plstrain, "plastic strain", var.plstrain->size());

    // Strain rate and plastic strain rate do not need to be checkpointed,
    // so we don't have to distinguish averged/non-averaged variants.
    double_vec *delta_plstrain = var.delta_plstrain;
    if (!disable_averaging && is_averaged) {
        // average_strain_rate = delta_strain / delta_t
        delta_plstrain = &delta_plstrain_avg;
    }
    #pragma omp parallel for default(none) shared(var, delta_plstrain_avg, inv_dt)
    for (std::size_t i=0; i<delta_plstrain_avg.size(); ++i) {
        delta_plstrain_avg[i] *= inv_dt;
    }
    bin.write_array(*delta_plstrain, "plastic strain-rate", delta_plstrain->size());

    tensor_t *strain_rate = var.strain_rate;
    if (!disable_averaging && is_averaged) {
        // average_strain_rate = delta_strain / delta_t
        strain_rate = &strain0;
        double *s0 = strain0.data();
        const double *s = var.strain->data();
        #pragma omp parallel for default(none) shared(var, strain0, inv_dt, s, s0)
        for (int i=0; i<strain0.num_elements(); ++i) {
            s0[i] = (s[i] - s0[i]) * inv_dt;
        }
    }
    bin.write_array(*strain_rate, "strain-rate", strain_rate->size());

    bin.write_array(*var.strain, "strain", var.strain->size());
    bin.write_array(*var.stress, "stress", var.stress->size());

    bin.write_array(*var.viscosity, "viscosity", var.viscosity->size());

    if (!disable_averaging && is_averaged) {
        double *s = stress_avg.data();
        double tmp = 1.0 / average_interval;   // one sample per step of the window
        #pragma omp parallel for default(none) shared(var, stress_avg, tmp, s)
        for (int i=0; i<stress_avg.num_elements(); ++i) {
            s[i] *= tmp;
        }
        bin.write_array(stress_avg, "stress averaged", stress_avg.size());
    }

    double_vec tmp(var.nelem);
    #pragma omp parallel for default(none) shared(var, tmp)
    for (int e=0; e<var.nelem; ++e) {
        tmp[e] = var.mat->rho(e);
    }
    bin.write_array(tmp, "density", tmp.size());

    #pragma omp parallel for default(none) shared(var, tmp)
    for (int e=0; e<var.nelem; ++e) {
        tmp[e] = elem_quality(*var.coord, *var.connectivity, *var.volume, e);
    }
    bin.write_array(tmp, "mesh quality", tmp.size());

    if (var.mat->rheol_type & MatProps::rh_rsf) {
        bin.write_array(*var.dyn_fric_coeff, "dynamic friction coefficient", var.dyn_fric_coeff->size());
        bin.write_array(*var.state_variable, "friction state variable", var.state_variable->size());
    }

    // bin.write_array(*var.mass, "mass", var.mass->size());
    // bin.write_array(*var.tmass, "tmass", var.tmass->size());
    // bin.write_array(*var.volume_n, "volume_n", var.volume_n->size());
    // bin.write_array(*var.volume, "volume", var.volume->size());
    // bin.write_array(*var.edvoldt, "edvoldt", var.edvoldt->size());

    #pragma omp parallel for default(none) shared(var, tmp)
    for (int e=0; e<var.nelem; ++e) {
        // Find the most abundant marker mattype in this element
        int_vec &a = (*var.elemmarkers)[e];
        tmp[e] = std::distance(a.begin(), std::max_element(a.begin(), a.end()));
    }
    bin.write_array(tmp, "material", tmp.size());
    write_derived_fields(bin, param_, var, *strain_rate,
                         (!disable_averaging && is_averaged) ? stress_avg : *var.stress, tmp);

    bin.write_nodal_vec_array(*var.force, "force", var.force->size());
    if (param_.control.has_PT && var.PT_force_residual_valid)
        bin.write_nodal_vec_array(*var.force_residual, "PT residual force", var.force_residual->size());

    array_t displacement(var.nnode);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, displacement)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int n = 0; n < var.nnode; ++n)
        for (int d = 0; d < NDIMS; ++d)
            displacement[n][d] = (*var.coord)[n][d] - (*var.coord0)[n][d];
    #pragma acc wait
    bin.write_nodal_vec_array(displacement, "displacement", displacement.size());

    bin.write_array(*var.coord0, "coord0", var.coord0->size());

    bin.write_array(*var.bcflag, "bcflag", var.bcflag->size());

    if (is_checkpoint)
        write_checkpoint_arrays(bin, var, stage);

    const bool backup = may_overwrite_ && (frame == start_frame_);
    std::snprintf(filename, 255, "%s.marker.%06d.vtkhdf", modelname.c_str(), frame);
    if (!(has_marker_output && param_.sim.has_separate_marker_file)) {
        // A marker file that an earlier run left under this name is not of this frame.
        if (backup) rename_to_old_backup(filename);
        else std::remove(filename);
    }
    if (has_marker_output) {
        const auto write_markers = [&var](HDF5Output& out) {
            for (auto ms=var.markersets.begin(); ms!=var.markersets.end(); ++ms) {
                out.write_block_metadata(var, (*ms)->get_name(), *ms);
                (*ms)->write_save_file(var, out);
            }
        };
        if (param_.sim.has_separate_marker_file) {
            HDF5Output marker_bin(filename, hdf5_compression_level, backup);
            marker_bin.write_run_provenance(build, cpu, dev, restart_from, peak_rss_gib);
            write_markers(marker_bin);
            marker_bin.write_fieldData(var.time/YEAR2SEC, "time_yr");
            marker_bin.write_fieldData(var.steps, "steps");
        } else {
            write_markers(bin);
        }
    }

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

    frame ++;

}


void Output::write(Variables& var)
{
    ScopedTimer timer(var.func_time.output_time);
    _write(var, true);
    var.noutput += 1;
}


void Output::write_exact(Variables& var, CheckpointStage stage)
{
    ScopedTimer timer(var.func_time.output_time);
    _write(var, true, true, stage);
    // check for NaN in var
    check_nan(var);
    (var.markersets)[0]->check_marker_elem_consistency(var);
    var.noutput += 1;
}

void Output::write_exact_error(const Variables& var)
{
    _write(var, false, true);
    // check for NaN in var
    check_nan(var);
    (var.markersets)[0]->check_marker_elem_consistency(var);
}


void Output::average_fields(Variables& var)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Average, var)) return;
#endif
    average_fields(var, average_interval, time0, coord0, strain0, stress_avg, delta_plstrain_avg);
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


// The state a restart needs beyond the fields of every frame, into the frame's grid block.
void Output::write_checkpoint_arrays(HDF5Output& bin, const Variables& var,
                                     CheckpointStage stage) const
{
    bin.write_scalar(var.info_display_next_step, "info_display_next_step");
    bin.write_scalar(var.compensation_pressure, "compensation_pressure");
    bin.write_scalar(var.bottom_temperature, "bottom_temperature");
    bin.write_scalar(var.dt, "dt");
    bin.write_scalar(var.max_global_vel_mag, "max_global_vel_mag");
    bin.write_scalar(var.reference_frame_time, "reference_frame_time");

    bin.write_scalar(var.last_remesh_time, "last_remesh_time");
    const double_vec controls = dt_controls(param_);
    bin.write_scalar(1, "dt controls version");
    bin.write_aux_array(controls, "dt controls", controls.size());
    const MonitorCheckpoint monitor = monitor_checkpoint(param_, var);
    if (!monitor.positions.empty()) {
        bin.write_scalar(param_.monitor.num_points, "monitor point count");
        bin.write_aux_array(monitor.positions, "monitor point positions", monitor.positions.size());
        bin.write_aux_array(monitor.elements, "monitor point elements", monitor.elements.size());
        bin.write_aux_array(monitor.weights, "monitor point weights", monitor.weights.size());
    }
    if (param_.control.has_hydraulic_diffusion)
        bin.write_array(*var.dppressure, "pending pore pressure increment", var.dppressure->size());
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

    bin.write_array(*var.segment, "segment", var.segment->size());
    bin.write_array(*var.segflag, "segflag", var.segflag->size());
    // Note: regattr is not needed for restarting
    // bin.write_array(*var.regattr, "regattr", var.regattr->size());

    bin.write_array(*var.surfinfo.edvacc_surf, "dv surface acc", var.surfinfo.edvacc_surf->size());
    {   // which top facet each "dv surface acc" entry belongs to: a restart matches them by facet
        const int_vec ids = top_facet_ids(var);
        bin.write_array(ids, "dv surface acc facets", ids.size());
    }
    bin.write_array(*var.surfinfo.dhacc, "dhacc", var.surfinfo.dhacc->size());

    bin.write_array(*var.volume_old, "volume_old", var.volume_old->size());
    bin.write_array(*var.plstrain_remesh, "plstrain_remesh", var.plstrain_remesh->size());
    bin.write_array(*var.init_elem_size_n, "init_elem_size_n", var.init_elem_size_n->size());
    bin.write_array(*var.refined_elem_size_n, "refined_elem_size_n",
                    var.refined_elem_size_n->size());
    // The last surface-process dh: a PT-loop remesh in the first step after a restart reads it (R3,
    // compute_metric_field) before surface_processes refreshes it. Per node: a restart re-sorts
    // surfinfo.top_nodes by x.
    {
        double_vec dh_n(var.nnode, 0.0);
        for (int i = 0; i < var.surfinfo.ntop; ++i)
            dh_n[(*var.surfinfo.top_nodes)[i]] = (*var.surfinfo.dh)[i];
        bin.write_array(dh_n, "surface dh", dh_n.size());
    }

    // Restored side-wall columns (remeshing_option 13, SideProfile): side_prof_sizes = {nnode,
    // nelem, 2D node-support size / 3D facet count}, NSIDEWALL each, then the per-wall arrays.
    {
        char aname[64];
        int_vec psz(3 * NSIDEWALL, 0);
        int total = 0;
        bool shifted = false;
        for (int t = 0; t < NSIDEWALL; ++t) {
            const SideProfile &prof = var.side_profile[t];
            psz[t]                 = prof.nnode();
            psz[NSIDEWALL + t]     = prof.nelem();
#ifdef THREED
            psz[2 * NSIDEWALL + t] = prof.nfacet();
#else
            psz[2 * NSIDEWALL + t] = (int)prof.node_support_arr.size();
#endif
            total += prof.nnode();
            shifted = shifted || prof.wall_shift != 0.;
        }
        // also with every column erased: the kept wall shifts continue the entry reference
        if (total > 0 || shifted) {
            bin.write_aux_array(psz, "side_prof_sizes", psz.size());
            double_vec shifts(NSIDEWALL), rises(NSIDEWALL);
            for (int t = 0; t < NSIDEWALL; ++t) {
                shifts[t] = var.side_profile[t].wall_shift;
                rises[t]  = var.side_profile[t].top_rise;
            }
            bin.write_aux_array(shifts, "side_prof_wall_shift", shifts.size());
            bin.write_aux_array(rises, "side_prof_top_rise", rises.size());
            for (int t = 0; t < NSIDEWALL; ++t) {
                const SideProfile &prof = var.side_profile[t];
                if (prof.empty()) continue;
                auto wrd = [&](const double_vec &a, const char *name) {
                    std::snprintf(aname, 64, "side_prof_%s.%s", name, SIDEWALL_NAME[t]);
                    bin.write_aux_array(a, aname, a.size());
                };
                auto wri = [&](const int_vec &a, const char *name) {
                    std::snprintf(aname, 64, "side_prof_%s.%s", name, SIDEWALL_NAME[t]);
                    bin.write_aux_array(a, aname, a.size());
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
        bin.write_array(*var.stressyy, "stressyy", var.stressyy->size());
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
        bin.write_aux_array(vt_len, "vtopo_len", vt_len.size());
        bin.write_aux_array(vt_i, "vtopo_int", vt_i.size());
        bin.write_aux_array(vt_d, "vtopo_dbl", vt_d.size());
        // vtopo_dbl is variable length too (VirtualTopology::serialize()), so
        // its length is recorded alongside vtopo_len for the restart reader.
        int_vec vt_dlen(1, static_cast<int>(vt_d.size()));
        bin.write_aux_array(vt_dlen, "vtopo_dbl_len", vt_dlen.size());
    }
}
