#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>   // For realpath, std::free
#include <cstring>   // std::strlen for the .compaction row-length assert
#include <iterator>  // For std::distance
#include <iostream>
#include <limits>
#include <random>    // For std::random_device

#include "constants.hpp"
#include "parameters.hpp"
#include "bc.hpp"
#include "binaryio.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "markerset.hpp"
#include "matprops.hpp"
#include "compaction_flow.hpp"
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
    const double theta = 0.5 * std::atan2(2*s[2], s[0] - s[1]);
    // Tension-positive, z up: theta is the angle from +x toward +z of the most tensile axis,
    // which s3 takes; s1 is at a right angle. Shear with sxz > 0 stretches along (1, 1).
    s1[0] = mag * std::sin(theta);  s1[1] = -mag * std::cos(theta);
    s3[0] = mag * std::cos(theta);  s3[1] = mag * std::sin(theta);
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
        for (std::size_t e = 0; e < a.size(); ++e) a[e] = std::log10(rate[e] + tiny_strain_rate);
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

} // anonymous namespace


// One .compaction line, writer and same-name-restart reader sized from the SAME constant. The header
// of the 58 columns is 796 B. A reader buffer shorter than a line splits it, and the rewrite
// then shreds the log: keep this ahead of the row; the reader asserts the newline.
static const int CF_LINE_MAX = 1024;

// One row of the .compaction log and the '#' header that names its columns. Both grow one column at a
// time, so a column's name, number format and value cannot come apart. The same-name-restart
// rewrite compares the header against the one on disk: a restart that appends rows under a header
// of another layout gives a log whose widths match and whose columns are mislabelled, so an old
// header is kept only when it is byte-identical to this one.
struct CfRow {
    std::string header{"#"}, line;
};

static void cf_name(CfRow& row, const char* name)
{
    row.header += row.line.empty() ? ' ' : '\t';
    row.header += name;
    if (!row.line.empty()) row.line += '\t';
}

static void cf_int(CfRow& row, const char* name, int width, long long value)
{
    cf_name(row, name);
    char text[32];
    std::snprintf(text, sizeof(text), "%*lld", width, value);
    row.line += text;
}

static void cf_real(CfRow& row, const char* name, int width, int precision, double value)
{
    cf_name(row, name);
    char text[32];
    std::snprintf(text, sizeof(text), "%*.*e", width, precision, value);
    row.line += text;
}

// Compaction-flow budget/diagnostics: one line per output frame -> modelname.compaction.
// Columns: frame, step, time, dt, nsub, led_total (sum phi*vol), led_clamped, led_pinned_base,
// led_outflux (cumulative melt volume removed by the porosity clamps, the bottom-phi pin plus the
// remesh base re-seat (remeshing.cxx base_reseat_melt; material refilled from below the restored
// base), and net transport outflux respectively; var.cf_budget[0..2]),
// melt_plastic (cumulative melt CREATED (negative, removed-sign convention) by the plastic
// dilatancy source under mat.dilatancy_porosity_coeff, Stage C3; var.cf_budget[3]),
// led_voladv (cumulative advective-volume term -sum(phi*dvol): the sum(phi*vol) change from
// matrix compaction/dilation that the stiff-matrix transport drops -- attribution only, no
// phi change; dominates closure in vigorous-drain regimes; var.cf_budget[LED_VOLADV]. Its top-element
// share, booked in correct_surface_element, also carries their constant-phi surface moves: every one
// without extrusion, the shrinking ones with it), st_phi_min/max,
// st_pf_min/max [Pa], st_pc_absmax [Pa], st_divq_absmax [1/s],
// st_vd_absmax [m/s], then LIMITER-SATURATION counts (elements currently AT each limiter):
// lim_phi_bound (phi at porosity_min/max), lim_dvf_sat (|div(q)*dt| >= compaction_eigenstrain_max, the eigenstrain-
// clamp threshold; counted over ALL elements, whereas the clamp itself is applied off the top row),
// lim_pc_sat (|P_c| at the compaction_pc_limit_ratio clamp), lim_hf_cap (pf at the hydrofracture cap;
// plastic rheologies only), lim_bulk_yield (elements the bulk yield surface clamped in the last
// pf update; var.cf_nyield), and res_dc_h_min = min over percolating elements of the LOCAL
// compaction length over the element size, delta_c(phi, zeta_eff)/h -- the YPW resolution
// monitor (Stage C2): channels live on delta_c/sqrt(R); below ~8 they are mesh-pinned and
// the channel geometry means nothing. Saturated limiters = stabilizers overriding physics;
// the counts are the health metric every rheology-extension run is judged by.
// The last two columns are MAX-SINCE-THE-LAST-FRAME accumulators (cleared here, after the row
// is written), not instantaneous samples -- both track episodic excursions that a per-frame
// snapshot would step over:
//   res_pe_fmax      = melt-advection cell Peclet rho_f*cp_f*|q|*h/k_mix (unconditional under compaction flow;
//                 beyond ~2 the centered Galerkin advection term is under-diffused),
//   lam_dil_max = plastic-dilatancy demand against the compaction pressure scale,
//                 Lambda_dil = dphi_pl/(S_f*(rho_s-rho_f)*g*delta_c) with
//                 dphi_pl = 2*D_eff*(1-phi)*delta_plstrain (mat.dilatancy_porosity_coeff, Stage C3)
//                 -- one step's conjugate pf suction in units of p*. Calibration on the v2
//                 D-ladder: 5.8e-4 survived 50 kyr, 4.4e-2 died at 16.9 kyr, 4.1e-1 died at
//                 4.0 kyr (analysis/examples/52_c3_dilatancy_guard_metric.py).
// Both are 0 when their flag is off.
// melt_source (appended after lam_dil_max, NOT next to the other budget columns -- the
// append-only rule below) = cumulative melt volume CREATED by the prescribed conversion
// point source (fluid_source.gaussian_rate, doc/dev/compaction-flow-melting.md), REMOVED-sign
// convention like melt_plastic (melting accumulates negative); var.cf_budget[5].
// led_rock = cumulative SOLID volume vacated by rock melting
// (fluid_source.melting_law, Stage B of the same PRD; consolidation accumulates positive),
// REMOVED-sign convention; var.cf_budget[LED_ROCK]. Left out of heat_melt_debit while
// fluid_source.latent_heat > 0 (it then pays its own latent heat, below); with L = 0 it is
// athermal like the other paths and stays in the debit.
// heat_rock = cumulative latent heat applied by rock melting [J],
// heating positive (melting negative); == L*rho0[mattype_ref]*led_rock to round-off (the same
// rate feeds both; the subcycle sums it in pieces), so the ratio of the two columns is a live
// check of the energy/porosity pairing. Melt the phi clamps remove keeps its latent heat here
// and is repriced in heat_melt_debit through led_clamped. var.cf_heat_rock; 0 when L = 0.
// mk_solid = cumulative markers of mat.mattype_solidified_melt
// generated where melt consolidated (one per marker-share of solidified volume); 0 when that
// material is unset. var.cf_nsolid_markers.
// sol_cfl_eff_fmin = the smallest control.compaction_cfl_factor the residual
// guard put in use since the last frame; equals compaction_cfl_factor when the guard never acted.
// sol_mu = the PT sweeps' contraction ratio ||pf^k - pf^{k-1}|| /
// ||pf^{k-1} - pf^{k-2}|| at the final sweep of the substep that set sol_pt_resid_pf_fmax this frame; the
// residual after n sweeps is ~ mu^(n-1) (1-mu)/(1-mu^n). -1 with fewer than 3 sweeps. var.cf_mu_rmax.
// sol_sweeps_fmax = the most PT sweeps any substep took since the last frame: compaction_pt_sweeps
// unless control.compaction_pt_sweeps_max is set, 0 on the legacy single pass; Anderson iterations under
// control.compaction_pressure_solver = anderson. var.cf_nsweeps_max.
// sol_aa_fallback_fcount = Anderson substeps since the last frame that did not converge
// and were redone by the Picard path; 0 under picard. var.cf_aa_nfallback.
// sol_aa_solves_fcount, sol_aa_iters_mean, sol_aa_fb_substeps_fcount = the Anderson solves since the last
// frame, their mean map evaluations (-1 with none), and the Picard sub-substeps the redone ones ran
// (/ sol_aa_fallback_fcount = the mean redo count): the solver's work (sol_sweeps_fmax is a max, saturated at
// control.compaction_aa_maxit by one failed solve). Differences of the var.cf_aa_*_total running totals, which
// are per process: the first row of a restarted run reads 0, -1, 0.
// res_cb_rms, st_n_wet = the element-scale pressure checkerboard over the elements
// at the viscosity floor (computed in write_cf_budget), and the elements over mat.percolation_threshold.
// res_cb_rms = 0 means no element was checked: none at the floor (a mat.visc_fixed matrix above
// mat.min_viscosity), or a post-remesh row of a run without melting (ref_pressure_e is 0 until the next step).
// res_dc_h_melt = the MELT-WEIGHTED average of the same delta_c/h ratio res_dc_h_min minimizes,
// with weight w = max(phi - porosity_min, 0)*vol. READ THIS, NOT res_dc_h_min, IN ANY RUN THAT
// CHANNELS. res_dc_h_min is a RAW MINIMUM, and channeling necessarily drains the inter-channel
// regions to porosity_min, where delta_c ~ phi^((n_perm - m_visc)/2) collapses and PINS the
// minimum below the >= 3 legality floor at any affordable resolution -- two Tier-2
// verification runs were abandoned chasing that unsatisfiable gate. The measured ladder and
// the metric comparison live where they can be kept current, not here: the analysis
// example 64_legality_metric_where_it_acts.py.
// res_dc_h_min is still logged -- it flags that drainage HAS reached the floor -- but it is not
// the legality criterion. THREE CAVEATS on this column:
//  (a) an arithmetic weighted mean can sit above 3 while a slice of the melt is far below it;
//      when that matters, take the melt-weighted PERCENTILE (script 64 computes it).
//  (b) 3 is the hard floor, NOT the converged value 8 (Connolly & Podladchikov 2007; Dohmen &
//      Schmeling 2021) -- in the Tier-2 runs most of the melt sat below 8 even where this
//      column cleared 3, so say which bound is meant.
//  (c) weight-sum 0 => 0, the same "no data" sentinel res_dc_h_min uses (it also occurs at frame 0,
//      before var.zeta is filled), so consumers must mask res_dc_h_melt > 0 rather than reading 0
//      as maximally illegal.
// led_clip / led_outflux_raw: the ledger split of
// led_outflux. led_outflux_raw = cumulative dt*sum(divq_raw*vol) BEFORE the porosity-bound
// clip -- for the continuous nodal q the interior facet contributions cancel exactly, so this
// is the true boundary flux integral. led_clip = cumulative dt*sum((divq_clipped -
// divq_raw)*vol), the melt the clip creates/removes in the DOMAIN (removed-sign convention:
// clip-created melt accumulates negative, like melt_plastic). Identity: melt_outflux ==
// melt_outflux_raw + melt_clip (the NMD smoother is conservative); an honest closure uses
// melt_outflux_raw as the boundary term and melt_clip as its own line -- the pre-split
// closure was an algebraic identity in divq and could not detect the clip even in principle.
// Under control.compaction_facet_gate the facet rules are conservative in the domain: led_clip stays 0 and
// led_outflux_raw is the gated boundary flux. var.cf_budget[LED_CLIP] and [LED_OUTFLUX_RAW].
// heat_melt_debit = the OTHER SIDE of heat_extruded. The eruption heat credits
// (erupted melt mass)*L when melt crystallises at the surface; nothing in the compaction-flow system
// ever debits the latent heat that creating that melt would have absorbed, because the fluid
// phase has no energy state. This column makes the asymmetry visible:
//     heat_melt_debit = melt_rho * mat.extrusion_latent_heat * ( -(LED_CLAMPED + LED_VOLADV + LED_SOURCE + LED_CLIP + LED_PINNED_TOP) )
// i.e. the net melt CREATED DURING THE RUN by every non-conservative porosity path -- the
// porosity clamps, plastic dilatancy, the advective-volume term, the prescribed conversion
// source, the div(q) clip and the free-surface phi pin (removed-sign convention, so negating
// gives created-positive; rock melting is EXCLUDED only while it pays its own latent heat, see
// heat_rock);
// a net REMOVAL therefore reads negative, the latent heat that freezing would have released and
// nothing credited).
// It is a FLOW, deliberately not including the melt the IC placed at t = 0. That stock is also
// unpaid, and it is usually far larger -- on the tiny silicate case it is ~175x the whole
// eruption credit -- but it is a stock, not a flow, and mixing the two makes the column
// uninterpretable. Read it off the existing columns instead: led_total on the FIRST row, times
// melt_rho * extrusion_latent_heat.
// LED_CLIP led_clip is melt CREATED IN-DOMAIN by the div(q) porosity-bound clip, so it is counted HERE
// and not in the boundary column: LED_OUTFLUX == LED_OUTFLUX_RAW + LED_CLIP, and parameters.hpp's own contract is "the
// honest closure uses LED_OUTFLUX_RAW with LED_CLIP as its own ledger line". Excluded: LED_OUTFLUX_RAW is a REMOVAL through the
// boundaries, and LED_OUTFLUX would double-count LED_CLIP.
// LED_PINNED_TOP led_pinned_top is INCLUDED here, the OPPOSITE of the bottom pin LED_PINNED below, and the asymmetry
// is the point: the base is a sealed wall, so LED_PINNED is exactly what the facet flux could not supply
// and belongs with the boundary; the top face is an unconditional one-way valve whose whole
// throughput LED_OUTFLUX_RAW already books, so the pin's overwrite lands afterwards on melt that never crossed
// anything -- an in-domain fabrication (or deletion), which is what this column measures.
// LED_VOLADV led_voladv is INCLUDED, on the criterion the column is built on -- melt volume appearing
// with no flux and no absorbed L. compaction_flow.cxx's own Stage 2b header settles it: the transport
// Dphi/Dt = -div(q) DROPS the -phi*div(v_s) term, so sum(phi*vol) really does change by
// sum(phi*dvol) with nothing crossing a facet. It is not a reconciliation term for a conserving
// phi equation; it measures a non-conservation. Nor is it a small correction: 210x the other
// in-domain slots on cf-basefeed-tiny. The 12.2x shrink and sign flip measured on the extrude
// cases (analysis/examples/179) were this term largely CANCELLING the porosity_background_relax sponge,
// which injected melt while the matrix compacted; that sponge is retired, so the cancellation is
// gone and only the volume term itself remains -- the magnitude argument stands, the worked
// numbers describe a configuration that no longer exists. One
// caveat from Stage 2b: a remesh rebuilds volume_old, so its tick there is meaningless and the
// cumulative column inherits that.
// LED_PINNED led_pinned_base is EXCLUDED from the debit and counted with the BOUNDARY term instead. The
// fix_bottom_porosity pin is a Dirichlet condition on the bottom row -- the same object as a fixed
// bottom temperature -- so the melt it supplies enters from below the domain and brings its latent
// inventory with it. Being applied cell-centred rather than as a facet flux changes where the
// algebra sits, not the provenance. It does not double-count the base Darcy influx in LED_OUTFLUX_RAW: LED_OUTFLUX_RAW is
// the facet divergence and LED_PINNED is the override applied to the same cells afterwards, i.e. exactly
// what the flux failed to supply, so the two SUM to the boundary supply. Measured on the first case
// that pairs the pin with a live eruption heat (benchmarks-cores/solitary-wave/b2d-geo-ext, 20 kyr):
// routing LED_PINNED here instead of into the debit shifts heat_melt_bnd by +2.46e9 J, -0.15 % of the term.
// No cf-t0 case exercises that pairing, so the gate cannot see this.
// It uses the extrusion's own L so that the
// two columns are commensurate, which also means both are 0 when the eruption heat is off.
// heat_extruded - heat_melt_debit is the NET energy the extrusion machinery adds; if the erupted
// melt was entirely manufactured, that difference goes to ~0. Only the conversion source (LED_SOURCE) is a
// genuine phase change -- the rest are numerical, and their appearance here is the point.
// SCOPE: in-domain porosity creation only. The companion column heat_melt_bnd covers the other
// flow, melt crossing a boundary.
// heat_melt_bnd = melt_rho * mat.extrusion_latent_heat
//                 * ( led_pinned_base + led_outflux_raw - led_extruded )
// This is the PROVENANCE of the eruption credit, not a second error term -- a distinction worth
// stating because it is easy to get backwards. Latent heat is conserved as long as every L released
// was previously absorbed somewhere in the accounted system. Melt imported across a boundary brings
// latent inventory from outside (the base), and releasing it inside is then a GENUINE
// heat source fed by that boundary, not a fabrication. Melt created inside the domain without
// absorbing L is the fabrication, and that is heat_melt_debit.
// So: removed-sign like the slots it is built from, so NEGATIVE = net import = the share of
// heat_extruded that is boundary-fed and therefore legitimate; POSITIVE = net export of latent
// inventory. What IS unbooked at a boundary is the SENSIBLE share, mass*cp_f*(T_melt - T_ref),
// which this column cannot express (see below).
// led_extruded is subtracted because that share IS booked -- the eruption credit pays L on it when
// it crystallises -- and without the subtraction the term comes out exactly equal to heat_extruded
// on a case whose whole outflux erupts, which is the double count.
// It is the LATENT share only, and the sensible share is the one genuinely unbooked at a boundary.
// It cannot be formed here: the fluid has no temperature of its own, and getting one would need a
// flux-weighted per-facet accumulator over the boundary, i.e. real new state rather than a derived
// column. That remains an open gap.
// PRECISION: when essentially the whole outflux erupts, this is a small difference of two large
// nearly-equal numbers (2-D case: 5.17696e4 - 5.17696e4). The column is computed in double, so read
// it from the column; recomputing it from the 9-figure printed led_outflux and led_extruded loses
// about three digits.
// Both companion columns use the extrusion's own L so all three are commensurate.
// Reading the three together tells you where the eruption heat came from. 3-D smoke case:
// heat_melt_bnd = -1.22x the credit, so the credit is entirely boundary-fed -- 2.5e5 of melt enters
// across the base beyond what erupted -- and is legitimate. 2-D case: heat_melt_bnd is -0.001x, so
// nothing came in; the erupted melt was drawn down from the melt the IC placed at t = 0, whose L
// was never absorbed, so that credit IS fabricated. That initial stock is the third term and it
// needs no column: led_total on the FIRST row times melt_rho * extrusion_latent_heat (175x the
// credit in 2-D, 300x in 3-D).
// BOTH ARE DIAGNOSTICS, not corrections: nothing subtracts either from var.temperature.
// heat_adv is the ENERGY ledger, [J], heating positive: the domain- and time-integral of the
// melt-borne heat update_temperature ASSEMBLED, accumulated there per step as (summed element
// power) * dt. It carries its term's gating, so it reads exactly 0 when the term is not applied
// (advection under control.porosity_evolution_option = 3). update_temperature folds every source
// into ONE residual before the nodal update, so this column is the only record of the term in one
// run. The per-element field "fluid heat advection" [W/m^3] is the same expression in space.
// TWO THINGS IT IS NOT:
//  - the heat that reached the temperature field. Each element's source is assembled as
//    NODES_PER_ELEM equal shares, and the share landing on a BOUNDZ1 node is overwritten by
//    surface_temperature while a BOUNDZ0 node is skipped entirely, so the Dirichlet-adjacent
//    fraction never enters the internal energy.
//  - an internal source. It is melt-borne enthalpy delivered to the SOLID field; the melt phase
//    has no energy state in this code, so the companion debit is unbooked, exactly as for
//    heat_extruded (see heat_melt_debit above).
// Per-remesh hole: reallocate_variables zero-fills darcy_flux, and update_temperature runs
// before it is refilled, so each remesh drops about one step from the ledger -- the melt_voladv
// caveat above, in a different place. Nor is it bit-comparable across OMP thread counts: it is a
// floating-point reduction, like cf_budget.
// A NEW COLUMN goes into its group: led_ (melt ledger), heat_, st_ (state at the frame), lim_
// (limiter counts), res_ (resolution), sol_ (solver work), nmd_, mk_ (markers). A name that ends
// in _fmax, _fmin or _fcount is a maximum, a minimum or a count since the last frame. Readers take
// the columns by the names of the '#' header.
void Output::write_cf_budget(const Variables& var, double dt)
{
    const Param& param = param_;
    double phi_lo = param.mat.porosity_min, phi_hi = param.mat.porosity_max;
    double bound_eps = 1e-12;
    // This writer re-derives the kernel's clamp/cap criteria and must never drift from it, so it
    // reads the SAME control.compaction_ps_from_ref flag the kernel uses to pick P_s.
    const bool ps_from_ref = param.control.compaction_ps_from_ref;
    const bool has_plastic = (param.mat.rheol_type & MatProps::rh_plastic) != 0;
    CfDatum datum = cf_datum_setup(param, var);   // non-const: gcc 8 rejects const in shared()
    // The kernel's references below the current surface, the water above it included.
    SurfaceReference sref;
    sref.build(param, var);

    // Local-compaction-length resolution monitor (see the header comment): needs the same
    // zeta_eff(P_e) the pair kernel uses, so the sigmoid parameters are rebuilt identically.
    double dw_R = param.mat.decompaction_weakening;
    double dw_lam = 0.0;
    if (dw_R > 1.0) {
        const int mref = (param.mat.mattype_ref >= 0 && param.mat.mattype_ref < param.mat.nmat)
                       ? param.mat.mattype_ref : 0;
        // NEVER-DRIFT TWIN of the kernel's dw_lam (compaction_flow.cxx; |drho| explained there).
        dw_lam = param.mat.decompaction_weakening_width
               * std::abs(param.mat.rho0[mref] - cf_rho_f(param))
               * param.control.gravity * var.delta_c_bg;
    }

    double melt_total = 0.0, vap_total = 0.0;   // vap_total: sum(phi_vap*vol), cavitation void volume
    double phi_min = 1.0, phi_max = 0.0;
    double pf_min = std::numeric_limits<double>::max(), pf_max = -pf_min;
    double pc_absmax = 0.0, divq_absmax = 0.0;
    double dc_h_min = std::numeric_limits<double>::max();
    // Melt-weighted companion to dc_h_min (see the header comment): accumulate
    // sum(w*dc/h) and sum(w) with w = the melt volume ABOVE the porosity floor.
    double dc_h_wsum = 0.0, dc_h_wacc = 0.0;
    long n_phi_bound = 0, n_dvf_sat = 0, n_pc_sat = 0, n_hf_cap = 0;
    // NMD sub-patch penalty (control.nmd_stab_modulus): sigma_hg is force-only, so this column is
    // the only place it shows. n_hg is the armed element count.
    double sig_hg_max = 0.0;
    long n_hg = 0;
    for (int e = 0; e < var.nelem; ++e) {
        const double phi = (*var.porosity)[e];
        const double pf = (*var.fluid_pressure)[e];
        const double pc = (*var.compaction)[e];
        const double divq = (*var.divq)[e];
        const double vol = (*var.volume)[e];

        melt_total += phi * vol;
        vap_total  += (*var.cf_phi_vap)[e] * vol;

        // Mirrors the update_force penalty exactly (fields.cxx): the ratio/absolute split and
        // the dead band must never drift from it.
        if (param.control.nmd_stab_modulus > 0) {
            const double ex_hg = std::fabs((*var.vol_drift)[e])
                               - param.control.nmd_stab_deadband;
            if (ex_hg > 0) {
                const double k_hg = (param.control.nmd_stab_modulus < 1.0)
                    ? param.control.nmd_stab_modulus * var.mat->bulkm(e)
                    : param.control.nmd_stab_modulus;
                const double s_hg = k_hg * ex_hg;
                if (s_hg > sig_hg_max) sig_hg_max = s_hg;
                ++n_hg;
            }
        }
        if (phi < phi_min) phi_min = phi;
        if (phi > phi_max) phi_max = phi;
        if (pf < pf_min) pf_min = pf;
        if (pf > pf_max) pf_max = pf;
        if (std::abs(pc) > pc_absmax) pc_absmax = std::abs(pc);
        if (std::abs(divq) > divq_absmax) divq_absmax = std::abs(divq);

        // Rock melting may leave phi past a bound with no limiter acting (frozen below phi_lo,
        // melted past phi_hi): there count only the elements AT a bound.
        if ((param.bc.melting_law != cf_melting_off)
                ? (std::abs(phi - phi_lo) <= bound_eps || std::abs(phi - phi_hi) <= bound_eps)
                : (phi <= phi_lo + bound_eps || phi >= phi_hi - bound_eps)) ++n_phi_bound;


        // Re-derive the clamp/cap references exactly as the kernel does (compute_compaction /
        // evolve_pore_pressure), so "saturated" means "the limiter is binding right now":
        // P_s via zeff (solid, attenuated with topo_ref_attenuation), pf_hyd via elev (fluid
        // column, always columnar).
        double c[NDIMS];
        for (int d = 0; d < NDIMS; ++d) c[d] = (*var.coord_e)[e][d];
        double P_s = ps_from_ref ? sref.pressure(param, c)
                                 : -trace((*var.stress)[e]) / NDIMS;

        // has_bulk_yield: the kernel skips the hf cap on pair elements (the pair clamp
        // supersedes it) -- mirror that here or n_hf_cap over-counts.
        if (has_plastic && !(param.mat.has_bulk_yield && param.control.compaction_yp_pair)) {
            const double ten_max = var.mat->strength_here(e, (*var.plstrain)[e]).strength.ten_max;
            const double pf_hyd = cf_pf_datum(datum, (*var.coord_e)[e][NDIMS-1], sref.rock.elev((*var.coord_e)[e]));
            const double pf_cap = std::max(P_s, pf_hyd) + ten_max;
            // The tolerance must scale with the cap's own MARGIN (ten_max, the distance from the
            // background attractor to the cap): 1e-3*|pf_cap| can EXCEED that margin (pf_cap is
            // dominated by the lithostat), and the column would report the background as saturated.
            if (pf >= pf_cap - 1e-3 * std::max(ten_max, 1.0)) ++n_hf_cap;
        }
    }

    double vd_max2 = 0.0;
    #pragma omp parallel for default(none) shared(var) reduction(max:vd_max2)
    for (int n = 0; n < var.nnode; ++n) {
        double m2 = 0.0;
        for (int d = 0; d < NDIMS; ++d)
            m2 += (*var.vel_d)[n][d] * (*var.vel_d)[n][d];
        if (m2 > vd_max2) vd_max2 = m2;
    }

    // No percolating element leaves dc_h_min at DBL_MAX -- write 0 (a "no data" sentinel that
    // cannot be confused with a real resolution ratio).
    if (dc_h_min == std::numeric_limits<double>::max()) dc_h_min = 0.0;
    // Same "no data" sentinel convention: 0 when no percolating element carries melt above
    // the floor (weights all zero), which cannot be confused with a real ratio.
    const double dc_h_melt = (dc_h_wsum > 0.0) ? dc_h_wacc / dc_h_wsum : 0.0;

    // T2-S4 PT-residual telemetry: warn at FRAME cadence only (one line, never per step --
    // the Peclet/Lambda_dil flood lesson), then let the columns carry the record.
    if (param.control.compaction_pt_tol > 0.0
        && std::max(var.cf_pt_resid_pf, var.cf_pt_resid_ps) > param.control.compaction_pt_tol)
        std::cerr << "Warning: PT-sweep residual pf " << var.cf_pt_resid_pf
                  << " / P_s " << var.cf_pt_resid_ps
                  << " > control.compaction_pt_tol = " << param.control.compaction_pt_tol
                  << " (frame " << frame << "; max since last frame) -- the split is not "
                  << "converged at compaction_pt_sweeps = " << param.control.compaction_pt_sweeps
                  << " (Tier-2 M1/T2-S4).\n";

    // Run-3 Stage-0 accumulator monitor: per-STEP log growth of |P_c|max between frames,
    // pc_efold_step = ln(|P_c|max^n / |P_c|max^prev) / (steps since last frame). THE
    // between-step detector the zeta-undamped volumetric accumulator needed (the
    // within-sweep residuals cannot see it: the growth is step-over-step, not
    // sweep-over-sweep). Pre-registered targets on cf-terz2-load: ~0.029/step at
    // r_zeta = 1e3, ~0.005/step at r_zeta = 1 (run-3 review section 2.2). NaN = no
    // previous frame or a degenerate |P_c| (never 0 -- a zero growth is a real steady
    // state; the X8 sentinel lesson). Caveats (reviewer): the state is not checkpointed
    // (first post-restart row = NaN), and under has_output_during_remeshing the first
    // e-fold after a remesh conflates the SPR remap jump with real growth -- read the
    // trend, not single post-remesh rows.
    double pc_efold_step = std::numeric_limits<double>::quiet_NaN();
    if (pc_prev_absmax_ > 0.0 && pc_absmax > 0.0 && var.steps > step_prev_ && step_prev_ >= 0)
        pc_efold_step = std::log(pc_absmax / pc_prev_absmax_) / (var.steps - step_prev_);
    pc_prev_absmax_ = pc_absmax;
    step_prev_ = var.steps;
    const long long aa_solves = var.cf_aa_solves_total - aa_solves_prev_;
    const double aa_iters_mean = aa_solves > 0
        ? double(var.cf_aa_iters_total - aa_iters_prev_) / aa_solves : -1.0;
    const long long aa_fb_substeps = var.cf_aa_fb_substeps_total - aa_fb_substeps_prev_;
    aa_iters_prev_ = var.cf_aa_iters_total;
    aa_solves_prev_ = var.cf_aa_solves_total;
    aa_fb_substeps_prev_ = var.cf_aa_fb_substeps_total;

    // See the column note above: the latent heat never absorbed for the melt this run created.
    // LED_ROCK (led_rock) is SOLID volume vacated (not melt volume), so its own ledger prices it at rho_s*L
    // (heat_rock); here, with L = 0, it is priced like the fluid columns.
    const double melt_created = -(var.cf_budget[LED_CLAMPED] + var.cf_budget[LED_PLASTIC] + var.cf_budget[LED_VOLADV]
                                  + var.cf_budget[LED_SOURCE] + var.cf_budget[LED_CLIP] + var.cf_budget[LED_PINNED_TOP]
                                  + (param.bc.latent_heat > 0.0 ? 0.0 : var.cf_budget[LED_ROCK]));
    const double heat_melt_debit = cf_rho_f(param) * param.mat.extrusion_latent_heat
                                   * melt_created;
    // The companion boundary term: melt that left or entered without its enthalpy. The extruded
    // share is booked by the eruption credit, so it comes out (see the column note above).
    const double melt_bnd = var.cf_budget[LED_PINNED] + var.cf_budget[LED_OUTFLUX_RAW]
                            - var.cf_melt_extruded;
    const double heat_melt_bnd = cf_rho_f(param) * param.mat.extrusion_latent_heat * melt_bnd;

    // cb_rms: the element-scale pressure checkerboard -- over the elements at the viscosity floor (the warm,
    // fast-compacting matrix), the rms of P_s/P_ref minus its face neighbours' mean. The pair's patch-smoothed
    // rows, the NMD stress and the nodal Darcy flux all miss such a pattern, so nothing restores it; in a wet
    // warm layer it grows until zero-pressure voids collapse the run (control.compaction_checkerboard_warn /
    // _stop). n_wet: elements over the percolation
    // threshold. Non-const locals: gcc 8 rejects const in shared().
    double cb_sum2 = 0.0;
    long n_cb = 0, n_wet = 0;
    // The calibration's warm filter (analysis example 363: viscosity < 1.01e14), on runs with
    // compaction_weakened_viscosity_floor = min_viscosity.
    // DEV(open, 2026-10-17): the max() of two different floors is unmeasured (commit
    //   "feat: NMD-smoothed melting source; checkerboard flag; pressure jump").
    double visc_floor = 1.01 * std::max(param.mat.visc_min, param.control.compaction_weakened_viscosity_floor);
    double phi_c_wet = cf_phi_c(param);
    #pragma omp parallel for default(none) shared(var, visc_floor, phi_c_wet) reduction(+:cb_sum2, n_cb, n_wet)
    for (int e = 0; e < var.nelem; ++e) {
        if ((*var.porosity)[e] > phi_c_wet) ++n_wet;
        const double pr = (*var.ref_pressure_e)[e];
        if ((*var.viscosity)[e] > visc_floor || !(pr > 0.0)) continue;
        double sum = 0.0;
        int cnt = 0;
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const int n = (*var.cf_face_nb)[e][i];   // < 0: a boundary facet
            if (n < 0 || !((*var.ref_pressure_e)[n] > 0.0)) continue;
            sum += -trace((*var.stress)[n]) / NDIMS / (*var.ref_pressure_e)[n];
            ++cnt;
        }
        if (cnt == 0) continue;
        const double d = -trace((*var.stress)[e]) / NDIMS / pr - sum / cnt;
        cb_sum2 += d * d;
        ++n_cb;
    }
    cf_cb_rms_ = (n_cb > 0) ? std::sqrt(cb_sum2 / n_cb) : 0.0;

    CfRow row;
    cf_int(row, "frame", 6, frame);
    cf_int(row, "step", 10, var.steps);
    cf_real(row, "time[s]", 12, 6, var.time);
    cf_real(row, "dt[s]", 12, 4, dt);
    cf_int(row, "nsub", 6, var.cf_nsub);
    cf_real(row, "led_total", 14, 8, melt_total);
    cf_real(row, "led_clamped", 14, 8, var.cf_budget[LED_CLAMPED]);
    cf_real(row, "led_pinned_base", 14, 8, var.cf_budget[LED_PINNED]);
    cf_real(row, "led_outflux", 14, 8, var.cf_budget[LED_OUTFLUX]);
    cf_real(row, "melt_plastic", 14, 8, var.cf_budget[LED_PLASTIC]);
    cf_real(row, "led_voladv", 14, 8, var.cf_budget[LED_VOLADV]);
    cf_real(row, "st_phi_min", 10, 4, phi_min);
    cf_real(row, "st_phi_max", 10, 4, phi_max);
    cf_real(row, "st_pf_min[Pa]", 12, 4, pf_min);
    cf_real(row, "st_pf_max[Pa]", 12, 4, pf_max);
    cf_real(row, "st_pc_absmax[Pa]", 10, 4, pc_absmax);
    cf_real(row, "st_divq_absmax[1/s]", 10, 4, divq_absmax);
    cf_real(row, "st_vd_absmax[m/s]", 10, 4, std::sqrt(vd_max2));
    cf_int(row, "lim_phi_bound", 8, n_phi_bound);
    cf_int(row, "lim_dvf_sat", 8, n_dvf_sat);
    cf_int(row, "lim_pc_sat", 8, n_pc_sat);
    cf_int(row, "lim_hf_cap", 8, n_hf_cap);
    cf_int(row, "lim_bulk_yield", 8, var.cf_nyield);
    cf_real(row, "res_dc_h_min", 10, 4, dc_h_min);
    cf_real(row, "res_pe_fmax", 10, 4, var.cf_pe_max);
    cf_real(row, "lam_dil_max", 10, 4, var.cf_lam_dil_max);
    cf_real(row, "led_source", 14, 8, var.cf_budget[LED_SOURCE]);
    cf_real(row, "res_dc_h_melt", 10, 4, dc_h_melt);
    cf_real(row, "led_clip", 14, 8, var.cf_budget[LED_CLIP]);
    cf_real(row, "led_outflux_raw", 14, 8, var.cf_budget[LED_OUTFLUX_RAW]);
    cf_real(row, "sol_pt_resid_pf_fmax", 10, 4, var.cf_pt_resid_pf);
    cf_real(row, "sol_pt_resid_ps_fmax", 10, 4, var.cf_pt_resid_ps);
    cf_int(row, "sol_noconv_fmax", 8, var.cf_nsolve_noconv);
    cf_real(row, "pc_efold_step", 10, 4, pc_efold_step);
    cf_int(row, "sol_nonmono_fmax", 8, var.cf_nsolve_nonmono);
    cf_int(row, "sol_nsub_demand_fmax", 8, var.cf_nsub_demand);
    cf_int(row, "lim_frame_hold", 8, var.cf_nhold);
    cf_int(row, "lim_cavit", 8, var.cf_ncavit);
    cf_real(row, "st_vap_total", 14, 8, vap_total);
    cf_real(row, "led_extruded", 14, 8, var.cf_melt_extruded);
    cf_real(row, "led_deposit", 14, 8, var.cf_depo_extruded);
    cf_real(row, "heat_extruded[J]", 14, 8, var.cf_heat_extruded);
    cf_real(row, "heat_melt_debit[J]", 14, 8, heat_melt_debit);
    cf_real(row, "heat_melt_bnd[J]", 14, 8, heat_melt_bnd);
    cf_real(row, "heat_adv[J]", 14, 8, var.cf_heat_adv);
    cf_real(row, "led_pinned_top", 14, 8, var.cf_budget[LED_PINNED_TOP]);
    cf_real(row, "nmd_sig_max[Pa]", 14, 8, sig_hg_max);
    cf_int(row, "nmd_n_armed", 8, n_hg);
    cf_real(row, "led_rock", 14, 8, var.cf_budget[LED_ROCK]);
    cf_real(row, "heat_rock[J]", 14, 8, var.cf_heat_rock);
    cf_int(row, "mk_solid", 8, var.cf_nsolid_markers);
    cf_real(row, "sol_cfl_eff_fmin", 10, 4, var.cf_cfl_eff_min);
    cf_real(row, "sol_mu", 10, 4, var.cf_mu_rmax);
    cf_int(row, "sol_sweeps_fmax", 8, var.cf_nsweeps_max);
    cf_int(row, "sol_aa_fallback_fcount", 8, var.cf_aa_nfallback);
    cf_int(row, "sol_aa_solves_fcount", 8, aa_solves);
    cf_real(row, "sol_aa_iters_mean", 10, 4, aa_iters_mean);
    cf_int(row, "sol_aa_fb_substeps_fcount", 8, aa_fb_substeps);
    cf_real(row, "res_cb_rms", 10, 4, cf_cb_rms_);
    cf_int(row, "st_n_wet", 8, n_wet);
    row.header += '\n';
    row.line += '\n';
    // The reader below asserts CF_LINE_MAX on every line it parses; this is the write side of the
    // same contract.
    if (row.line.size() >= CF_LINE_MAX || row.header.size() >= CF_LINE_MAX)
        die(EXIT_INTERNAL_ASSERT, "CF_LINE_MAX is smaller than a .compaction row; raise it");

    std::string filename(modelname + ".compaction");

    // Same-name-restart backup/truncation, mirroring write_info.
    if (may_overwrite_ && frame == start_frame_) {
        std::vector<std::string> kept_lines;
        if (std::FILE *r = std::fopen(filename.c_str(), "r")) {
            char line[CF_LINE_MAX];
            while (std::fgets(line, sizeof(line), r)) {
                // A line that did not end in '\n' means the buffer is smaller than a row again:
                // classifying half a row drops it and concatenates the next one. Die instead.
                if (line[std::strlen(line) - 1] != '\n' && !std::feof(r))
                    die(EXIT_INTERNAL_ASSERT, "CF_LINE_MAX is smaller than a .compaction row; raise it");
                int f_col;
                if (line[0] == '#') {
                    // A header from a different layout cannot head rows this build writes.
                    // Drop everything and let the log restart empty (the original is already
                    // preserved by rename_to_old_backup below).
                    if (row.header != line) { kept_lines.clear(); break; }
                    kept_lines.push_back(line);
                }
                else if (std::sscanf(line, "%d", &f_col) == 1 && f_col < start_frame_)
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
    // Header whenever the log starts EMPTY, not only at frame 0 (a restart at frame > 0 whose
    // kept-lines rewrite left nothing behind): a headerless log can only be parsed by counting
    // columns -- which stops being unique the moment a column is removed and another appended in
    // the same change (the analysis reader).
    long existing = 0;
    if (std::FILE* probe = std::fopen(filename.c_str(), "r")) {
        std::fseek(probe, 0, SEEK_END);
        existing = std::ftell(probe);
        std::fclose(probe);
    }
    if (frame == 0 || existing <= 0) {
        f = std::fopen(filename.c_str(), "w");
        if (f)
            std::fputs(row.header.c_str(), f);
    }
    else
        f = std::fopen(filename.c_str(), "a");

    if (f == nullptr) {
        die_error(EXIT_IO_OPEN, "cannot open file '", filename, "' for writing");
    }
    if (std::fputs(row.line.c_str(), f) == EOF) {
        die_error(EXIT_IO_RW, "failed writing to file '", filename, "'");
    }
    std::fclose(f);
}


std::string frame_filename(const std::string& modelname, const char *kind, int frame)
{
    char number[16];  // "-2147483648" is 11 characters
    std::snprintf(number, sizeof(number), "%06d", frame);
    return modelname + '.' + kind + '.' + number + ".vtkhdf";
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
    HDF5Output bin(filename.c_str(), hdf5_compression_level,
                   may_overwrite_ && (frame == start_frame_));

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

    bin.write_point_vec_array(*var.vel, "velocity");
    if (use_held) {
        bin.write_point_vec_array(held_.velocity, "velocity averaged");
    } else if (alias_averages) {
        bin.write_array_alias("velocity", "velocity averaged", false);
    }
    
    bin.write_point_array(*var.temperature, "temperature");
    bin.write_point_array(*var.ppressure, "pore pressure");
    if (param_.has_porosity() && !var.pore_strain)
        bin.write_cell_array(*var.porosity, "porosity");
    if (var.matrix_pressure)
        bin.write_cell_array(*var.matrix_pressure, "matrix pressure");
    if (param_.control.has_hydraulic_diffusion && (var.mat->has_partial_saturation || var.created_pores)) {
        double_vec pore_saturation(var.nelem), effective_pore_saturation(var.nelem), relperm(var.nelem), density(var.nelem);
        const Param &param = param_;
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
    if ((var.pore_strain || var.mat->permeability_evolution_option) &&
        !param_.control.is_compaction_flow()) {
        double_vec phi(var.nelem), perm(var.nelem);
        for (int e = 0; e < var.nelem; ++e) {
            phi[e] = var.mat->phi(e);
            perm[e] = var.mat->perm(e);
        }
        bin.write_cell_array(phi, "porosity");
        bin.write_cell_array(perm, "permeability");
        if (var.plastic_porosity)
            bin.write_cell_array(*var.plastic_porosity, "structural porosity");
        if (var.created_pores)
            bin.write_point_array(*var.pore_fill,"created pore saturation");
        if (var.created_pores || var.mat->evolving_frame()) {
            for (int e = 0; e < var.nelem; ++e) phi[e] = var.mat->alpha_biot(e);
            bin.write_cell_array(phi,"Biot coefficient");
            for (int e = 0; e < var.nelem; ++e) phi[e] = var.mat->bulkm(e);
            bin.write_cell_array(phi,"drained bulk modulus");
            for (int e = 0; e < var.nelem; ++e) phi[e] = var.mat->shearm(e);
            bin.write_cell_array(phi,"drained shear modulus");
        }
    }
    if (var.pore_dilation) {
        bin.write_cell_array(*var.pore_dilation,"pore dilation");
        bin.write_cell_array(*var.pore_plastic_increment,"plastic volume increment");
    }
    if (var.fluid_split) {
        double_vec water(var.nnode);
        for (int n = 0; n < var.nnode; ++n) water[n] = nodal_fluid_mass(param_,var,n);
        bin.write_point_array(water,"fluid mass");
        bin.write_point_array(*var.fluid_split,"hydraulic split buffer");
        bin.write_point_array(*var.solid_mass,"solid mass");
        bin.write_point_array(*var.solid_capacity,"solid heat capacity");
        bin.write_point_array(*var.pending_temperature,"pending temperature increment");
    }
    bin.write_cell_array(*var.radiogenic_source, "radiogenic source");
    if (param_.porosity_is_melt()) bin.write_cell_array(*var.porosity, "melt fraction");
    if (param_.control.is_compaction_flow()) {
        bin.write_cell_array(*var.fluid_pressure, "fluid pressure");
        bin.write_point_vec_array(*var.vel_s, "velocity solid");
        bin.write_point_vec_array(*var.vel_d, "velocity segregation");
        bin.write_point_vec_array(*var.darcy_flux, "darcy flux");
        bin.write_cell_array(*var.zeta, "compaction viscosity");
        bin.write_cell_array(*var.compaction, "compaction pressure");
        bin.write_cell_array(*var.pf_target, "fluid pressure target");
        // Melt-borne advective heating rate [W/m^3], heating-positive. The one field that makes the
        // compaction-flow thermal contribution visible in a SINGLE run: update_temperature otherwise folds it
        // into one residual with conduction and the other sources. Integrate it over frames for a
        // dT, remembering that conduction redistributes what it deposits.
        bin.write_cell_array(*var.cf_adv_heat_rate, "fluid heat advection");
        // Rock melting (fluid_source.melting_law): the equilibrium target and the rate that
        // moved phi this step -- recomputed every step; a restart reads them back only for the frame
        // written before a remesh on its first step. The cache is filled inside the step, so frame 0
        // and the frame after a remesh (reallocate_variables zeroes it) carry zeros.
        if (param_.bc.melting_law != cf_melting_off) {
            bin.write_cell_array(*var.rock_melt_phi_eq, "rock melt phi_eq");
            bin.write_cell_array(*var.rock_melt_rate, "rock melt rate");
            bin.write_cell_array(*var.rock_melt_depl, "rock melt depletion");
            // Solidified melt waiting to become a marker: persistent state, restored on restart.
            if (param_.bc.melting_law == cf_melting_katz && param_.mat.mattype_solidified_melt >= 0)
                bin.write_cell_array(*var.rock_solid_acc, "rock solid acc");
        }
        // Fixed-stress lagged trace (control.compaction_fixed_stress): lagged state like compaction --
        // written when the flag is on so restart resumes bit-deterministically.
        if (param_.control.compaction_fixed_stress > 0.0)
            bin.write_cell_array(*var.cf_ps_old, "fixed stress ps_old");
        // Cavitation void porosity (mat.cavitation): persistent state, restored on restart.
        if (param_.mat.cavitation)
            bin.write_cell_array(*var.cf_phi_vap, "vapour porosity");
        // Plastic damage (mat.damage_strain_scale): persistent state, restored on restart.
        if (param_.mat.damage_strain_scale > 0.0)
            bin.write_cell_array(*var.cf_damage, "damage");
    }
    if (var.shear_heating_rate) {
        bin.write_cell_array(*var.shear_heating_rate, "shear heating");
        bin.write_cell_array(*var.pending_shear_heat, "pending shear heat");
    }

    bin.write_cell_array(*var.plstrain, "plastic strain");
    if (var.plastic_pore_content) {
        bin.write_cell_array(*var.plastic_pore_content, "plastic pore content");
        bin.write_cell_array(*var.pending_plastic_pore_content, "pending plastic pore content");
    }

    // NMD sub-patch drift state (control.nmd_stab_modulus): diagnostics and restart state.
    // Flag-gated so flag-off outputs stay byte-identical.
    if (param_.control.nmd_stab_modulus > 0) {
        bin.write_cell_array(*var.vol_drift, "vol drift");
        // The two knobs that PRICE this state. vol_drift is meaningless without them:
        // restarting with a different modulus or dead band re-prices (or dumps) the held
        // penalty stress silently. Same flag gate, so flag-off output stays byte-identical.
        bin.write_scalar(param_.control.nmd_stab_modulus, "nmd_stab_modulus");
        bin.write_scalar(param_.control.nmd_stab_deadband, "nmd_stab_deadband");
        // vol_drift above is DERIVED, so V_ref is the state that has to survive a restart
        // (its rule: the drift block in dynearthsol.cxx).
        bin.write_cell_array(*var.vol_ref, "vol ref");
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

    bin.write_cell_array(*var.deform_type, "deformation type");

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

    const bool backup = may_overwrite_ && (frame == start_frame_);
    const std::string marker_filename = frame_filename(modelname, "marker", frame);
    if (!(has_marker_output && param_.sim.has_separate_marker_file)) {
        // A marker file that an earlier run left under this name is not of this frame.
        if (backup) rename_to_old_backup(marker_filename.c_str());
        else std::remove(marker_filename.c_str());
    }
    if (has_marker_output) {
        const auto write_markers = [&var](HDF5Output& out) {
            for (auto ms=var.markersets.begin(); ms!=var.markersets.end(); ++ms) {
                out.write_block_metadata(var, (*ms)->get_name(), *ms);
                (*ms)->write_save_file(var, out);
            }
        };
        if (param_.sim.has_separate_marker_file) {
            HDF5Output marker_bin(marker_filename.c_str(), hdf5_compression_level, backup);
            write_markers(marker_bin);
            // The grid's sizes, of the type the frame's grid block holds them in.
            marker_bin.write_fieldData(long(var.nnode), "nnode");
            marker_bin.write_fieldData(long(var.nelem), "nelem");
            write_frame_metadata(marker_bin);
        } else {
            write_markers(bin);
        }
    }

    write_info(var, dt);
    if (param_.control.is_compaction_flow()) {
        write_cf_budget(var, dt);
        // pe_max and lam_dil_max are max-since-last-frame accumulators (see dynearthsol.cxx);
        // the frame boundary is here, so clear them now that the values have been recorded.
        const_cast<Variables&>(var).cf_pe_max = 0.0;
        const_cast<Variables&>(var).cf_lam_dil_max = 0.0;
        const_cast<Variables&>(var).cf_nsub_demand = 0;
        // T2-S4 residuals reset to the -1 "no multi-sweep data" sentinel (never 0 -- the
        // X8 lesson: 0 is a plausible residual and must stay unambiguous).
        const_cast<Variables&>(var).cf_pt_resid_pf = -1.0;
        const_cast<Variables&>(var).cf_pt_resid_ps = -1.0;
        const_cast<Variables&>(var).cf_cfl_eff_min = var.cf_cfl_eff;
        const_cast<Variables&>(var).cf_mu_rmax = -1.0;
        const_cast<Variables&>(var).cf_nsweeps_max = 0;
        const_cast<Variables&>(var).cf_aa_nfallback = 0;
        const_cast<Variables&>(var).cf_nsolve_noconv = 0;
        const_cast<Variables&>(var).cf_nsolve_nonmono = 0;
    }

    // if(dt / YEAR2SEC > 0.001)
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
    // else
    // {
    //     std::cout << "  Output # " << frame
    //           << ", step = " << var.steps
    //           << ", time = " << std::scientific << std::setprecision(5) << var.time << " sec"
    //           << ", vmax = " << var.max_global_vel_mag << " m/s"
    //           << ", dt = " << std::scientific << std::setprecision(5) << dt<< " sec"
    //           << ", wt = ";
    //     print_time_ns(run_time_ns);
    //     std::cout << "\n";
    // }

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
    _write(var, false, true);
    // check for NaN in var
    check_nan(var);
    (var.markersets)[0]->check_marker_elem_consistency(var);
}


void Output::read_averages(HDF5Input& bin, const Variables& var)
{
    if (!param_.sim.is_outputting_averaged_fields || average_interval <= 1) return;
    // A frame of a run without averages, or of an older build, may hold some of them or none;
    // the restart's first frames then link the averaged names to the step's own fields.
    const std::size_t n = var.nnode, e = var.nelem;
    if (bin.rows("velocity averaged") != n || bin.rows("strain-rate averaged") != e ||
        bin.rows("stress averaged") != e || bin.rows("plastic strain-rate averaged") != e)
        return;
    // A frame that links them to the step's own fields: its restarted frame links them too.
    if (bin.same_object("stress averaged", "stress"))
        return;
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
    // The step on which the average_fields() below opens a window, here or on the compute ranks.
    if (var.steps % average_interval == 1) {
        window_opened_ = true;
        awaits_window_ = false;
    }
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
    if (var.pending_shear_heat)
        bin.write_scalar(1, "shear heat version");
    if (var.created_pores) bin.write_aux_array(*var.created_pores,"created pore volume fractions");
    if (param_.control.porosity_evolution_option == 2)
        bin.write_scalar(2,"transport porosity model");
    if (var.fluid_split) {
        bin.write_scalar(1,"hydraulic content model");
        bin.write_scalar(2,"hydraulic coupling version");
        bin.write_scalar(int(var.fluid_pressure_consumed),"hydraulic pressure consumed");
        bin.write_scalar(var.fluid_reference_temperature,"fluid reference temperature");
        const auto reference = hydraulic_reference(param_);
        bin.write_aux_array(reference,"hydraulic reference law");
    }
    if (hydraulic_strain_form(param_))
        bin.write_scalar(1, "physical hydraulic step");
    if (hydraulic_uses_drained_wave_limit(param_))
        bin.write_scalar(1, "drained hydraulic timestep");
    bin.write_scalar(var.motion_dt, "motion dt");
    bin.write_scalar(1, "motion dt version");
    bin.write_scalar(var.last_step_dt, "last step dt");
    bin.write_cell_array(*var.delta_plstrain, "plastic strain increment");
    bin.write_scalar(var.max_global_vel_mag, "max_global_vel_mag");
    // The velocity cache the CURRENT mass arrays were built from (lags max_global_vel_mag
    // by up to slow_updates_interval steps -- restart rebuilds the mass from this).
    bin.write_scalar(var.mass_vel_mag, "mass_vel_mag");
    bin.write_scalar(var.reference_frame_time, "reference_frame_time");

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
    if (param_.control.has_hydraulic_diffusion && var.fluid_balance)
        bin.write_aux_array(*var.fluid_balance, var.fluid_split ? "fluid mass balance" : "fluid balance");
    if (var.energy_balance) {
        bin.write_aux_array(*var.energy_balance,"sensible energy balance");
        bin.write_aux_array(var.split_energy_balance,"fixed-stress energy balance");
    }
    if (var.pore_strain) {
        bin.write_scalar(1,"pore closure version");
        bin.write_cell_array(*var.pore_strain, "pore strain");
    }
    if (param_.control.has_hydraulic_diffusion)
        bin.write_point_array(*var.dppressure, "pending pore pressure increment");
    if (param_.control.hydraulic_dt_multiplier > 1)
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
    // Surface extrusion: the extrusive deposit accumulator awaiting markers (persistent, like
    // dv surface acc, and in the order of "dv surface acc facets"); the per-step hmelt_extr is
    // consumed within the step and not saved.
    if (param_.bc.surface_extrusion)
        bin.write_aux_array(*var.surfinfo.edvacc_extr, "dv surface extr");

    bin.write_cell_array(*var.volume_old, "volume_old");
    bin.write_cell_array(*var.plstrain_remesh, "plstrain_remesh");
    // The melt-change trigger baseline, kept in every run so the trigger can be turned on at a restart.
    bin.write_cell_array(*var.phi_excess_remesh, "phi_excess_remesh");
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
    if (param_.control.is_compaction_flow()) {
        bin.write_cell_array(*var.divq, "divq");
        // dt_cf: lagged state, checkpointed (its parameters.hpp field).
        bin.write_scalar(var.dt_cf, "dt_compaction");
        // control.compaction_cfl_factor guard state: lagged too (updated only at the compute_dt refresh).
        bin.write_scalar(var.cf_cfl_eff, "compaction_cfl_eff");
        bin.write_scalar(var.cf_pt_resid_win, "compaction_pt_resid_win");
        // The two halves of dt_cf (compute_dt), lagged with it: the Anderson path sizes its substeps from them.
        bin.write_scalar(var.dt_cf_diff, "dt_compaction_diff");
        bin.write_scalar(var.dt_cf_rate, "dt_compaction_rate");
        // Nodal porosity: ONE-STEP-LAGGED state -- the bottom-reservoir Darcy influx
        // (compute_darcy_flux) consumes phi_n BEFORE the same pass recomputes it, and the
        // projection source (porosity) has already been advanced by update_porosity,
        // so phi_n cannot be exactly reconstructed from the save file. Checkpointed for
        // bit-deterministic restart.
        bin.write_point_array(*var.phi_n, "phi_n");
        // Stress-convention tag: 1 = the PAIR wrote the stress diagonals under the
        // intrinsic-solid convention (evolve_pore_pressure); 0 = a non-pair compaction-flow run wrote them
        // (legacy meaning). restart() refuses a pair restart unless the tag is present AND = 1;
        // tagging every compaction-flow checkpoint 1 would wave through a mode-switching restart carrying
        // the (1-phi) P_e bias. Bump past 1 if the stored-stress meaning ever changes.
        bin.write_scalar(param_.control.compaction_yp_pair ? 1.0 : 0.0, "compaction_stress_conv");
        // Cumulative budget accumulators: true scalars.
        bin.write_scalar(var.cf_budget[LED_CLAMPED], "compaction_fluid_clamped");
        bin.write_scalar(var.cf_budget[LED_PINNED], "compaction_fluid_pinned");
        bin.write_scalar(var.cf_budget[LED_OUTFLUX], "compaction_fluid_outflux");
        bin.write_scalar(var.cf_budget[LED_PLASTIC], "compaction_fluid_plastic");
        bin.write_scalar(var.cf_budget[LED_VOLADV], "compaction_fluid_voladv");
        bin.write_scalar(var.cf_budget[LED_SOURCE], "compaction_fluid_source");
        bin.write_scalar(var.cf_budget[LED_CLIP], "compaction_fluid_clip");
        bin.write_scalar(var.cf_budget[LED_OUTFLUX_RAW], "compaction_fluid_outflux_raw");
        bin.write_scalar(var.cf_budget[LED_PINNED_TOP], "compaction_fluid_pinned_top");
        bin.write_scalar(var.cf_budget[LED_ROCK], "compaction_fluid_rock");
        if (param_.bc.surface_extrusion) {
            bin.write_scalar(var.cf_melt_extruded, "compaction_fluid_extruded");
            bin.write_scalar(var.cf_depo_extruded, "compaction_deposit_extruded");
            bin.write_scalar(var.cf_heat_extruded, "compaction_heat_extruded");
        }
        // OUTSIDE the extrusion guard: update_temperature feeds these on any compaction-flow run, and a write
        // narrower than the read would silently resume them at 0 on a non-extrusion restart.
        bin.write_scalar(var.cf_heat_adv, "compaction_heat_adv");
        bin.write_scalar(var.cf_heat_rock, "compaction_heat_rock");
        bin.write_scalar(static_cast<double>(var.cf_nsolid_markers), "compaction_nsolid_markers");
    }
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
