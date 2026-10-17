#include <algorithm>  // For std::is_sorted
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

#include "options.hpp"
#include "parameters.hpp"
#include "fields.hpp"
#include "monitor.hpp"
#include "matprops.hpp"
#include "prescribed_slip.hpp"
#include "phasechanges.hpp"
#include "utils.hpp"
#include "bc.hpp"
#include "compaction_flow.hpp"
#include "fields.hpp"


static void declare_point_source(opt::Registry &cfg, const char *section,
                                 Injection &source, bool fluid)
{
    const std::string group = std::string(section) + ".";
    const std::string point = group + "point_";
    cfg.add_options()
        ((group+"num_points").c_str(), opt::value<int>(&source.num_points)->default_value(0),
         fluid ? "Number of fluid point sources. Zero disables them."
               : "Number of heat point sources. Zero disables them.")
        ((point+"x").c_str(), opt::list()->default_value("[]"),
         "x coordinate of each point in metres.")
        ((point+"y").c_str(), opt::list()->default_value("[]"),
         "y coordinate of each point in metres (3D only).")
        ((point+"z").c_str(), opt::list()->default_value("[]"),
         "z coordinate of each point in metres.")
        ((point+"rate_model").c_str(), opt::value<std::string>()->default_value("constant_rate"),
         "Source schedule: constant_rate or total_amount.")
        ((point+"rate").c_str(), opt::list()->default_value("[0]"),
         fluid ? "Positive rates supply fluid volume and negative rates extract it."
               : "Heat rate in W (W/m per unit thickness in 2D). Positive supplies heat and negative removes it.")
        ((point+"total_amount").c_str(), opt::list()->default_value("[0]"),
         fluid ? "Signed fluid volume over the scheduled interval (positive supplies fluid)."
               : "Signed heat supplied over the scheduled interval, in J (J/m in 2D).")
        ((point+"start_time_in_yr").c_str(), opt::list()->default_value("[0]"),
         "Source start time in years.")
        ((point+"end_time_in_yr").c_str(), opt::list()->default_value("[]"),
         "Finite end times in years; alternative to duration.")
        ((point+"duration_in_yr").c_str(), opt::list()->default_value("[]"),
         "Positive schedule durations in years.")
        ;
}


static void declare_parameters(opt::Registry &cfg,
                               Param &p)
{
    /* To have a new input parameter declared as such in parameters.hpp,
     *
     *     struct SectionType {
     *         type name;
     *     }
     *     struct Param {
     *         SectionType section;
     *     }
     *
     * add this line in this function:
     *
     *     ("section.name", opt::value<type>(&p.section.name), "help string")
     *
     */

    // Built from the field table so the help can never drift from the catalog.
    const std::string info_fields_help =
        "Which items the on-screen status line shows, and in which order:\n"
        "  '[name, name, ...]', or '[]' to suppress the line. An unknown name is an error.\n"
        "Available: " + info_display_catalog() + "\n"
        "  min_q appears only on a moving-mesh quality check that measured it.\n"
        "  dt_compaction and compaction_* need control.porosity_evolution_option = 3; without it they warn and\n"
        "  are dropped, so one cfg fragment can serve compaction-flow and non-compaction-flow runs.\n"
        "  vmax_max, dt_min and compaction_nsub_max cover the interval since the PREVIOUS line,\n"
        "  not the output frame -- they see spikes an instantaneous field misses. dt_min\n"
        "  and compaction_nsub_max are true per-step extremes; vmax_max samples only every tenth\n"
        "  step, because that is how often vmax itself is recomputed.\n"
        "  compaction_aa_* (control.compaction_pressure_solver = anderson) cover that interval too: the mean and the\n"
        "  most iterations per Anderson solve, the solves redone by the Picard path, and the\n"
        "  mean Picard sub-substeps per redo -- the solver's work, which compaction_nsub (1 when the\n"
        "  Anderson CFL is uncapped) cannot show; '--' = no solve to average over.\n"
        "  eta extrapolates that interval's rate linearly, so it reads optimistic while\n"
        "  dt is falling; sps, beside it, is exact. '--:--:--' = no estimate.\n";

    cfg.add_options()
        ("fluid_source.num_wells", opt::value<int>(&p.bc.num_wells)->default_value(0),
         "Number of vertical rate-controlled wells. Requires control.has_hydraulic_diffusion.")
        ("fluid_source.well_x", opt::list()->default_value("[]"),
         "x coordinate of each well (in m).")
        ("fluid_source.well_y", opt::list()->default_value("[]"),
         "y coordinate of each well (in m, 3D only).")
        ("fluid_source.well_screen_top", opt::list()->default_value("[]"),
         "Top of each well screen (in m).")
        ("fluid_source.well_screen_bottom", opt::list()->default_value("[]"),
         "Bottom of each well screen (in m), below its top.")
        ("fluid_source.well_rate", opt::list()->default_value("[]"),
         "Supply rate of each well at period ratio 1, distributed over the screen "
         "(m^3/s in 3D, m^2/s per unit out-of-plane length in 2D). Positive injects, negative extracts.")
        ("fluid_source.num_well_period", opt::value<int>(&p.bc.num_well_period)->default_value(1),
         "Number of entries in the period table shared by all wells.")
        ("fluid_source.well_period_time_in_yr", opt::list()->default_value("[0]"),
         "Non-decreasing times of the shared well period table (in yr). Repeated times are steps.")
        ("fluid_source.well_period_ratio", opt::list()->default_value("[1]"),
         "Multiplier applied to every well rate, linear between the period times and held "
         "outside them. Each hydraulic substep uses its exact time average.")
        ;
    declare_point_source(cfg, "fluid_source", p.fluid_point_sources, true);
    declare_point_source(cfg, "heat_source", p.heat_point_sources, false);
    cfg.add_options()
        ("fluid_source.point_temperature", opt::list()->default_value("[]"),
         "Temperature (K) of the injected fluid of each point; requires has_darcy_heat_advection. "
         "The linear-content heat input is rho_f*c_f*Q*(T_in - T), using fluid properties of mat.mattype_ref. "
         "Injection with no temperature supplied and all extraction use the local fluid temperature.")

        ("fluid_source.melting_law", opt::value<std::string>()->default_value("off"),
         "Melting law of the compaction-flow conversion socket (doc/dev/compaction-flow-melting.md): off "
         "(default) or katz, at the reference lithostatic pressure of "
         "control.ref_pressure_option (no dynamic or compaction pressure). katz: the melt mass "
         "fraction relaxes toward the Katz et al. (2003) equilibrium F of the meltable rock "
         "(marker share of mat.mattype_meltable), Gamma_v = (F - "
         "m)*M/(rho_s*fluid_source.melt_time_in_yr), M the mixture mass per volume; only subsolidus rock "
         "(F = 0) consolidates. The law stays "
         "within fluid_source.melt_porosity_floor/ceiling, is two-sided like fluid_source.gaussian_rate "
         "(ledger led_rock), counts in the compaction_dphi_frac cap, and under control.compaction_yp_pair feeds the "
         "pf rows NMD-smoothed. Requires porosity_evolution_option = 3. "
         "Migration (DEV, 2026-10-15): control.has_rock_melting = yes is katz; "
         "mat.mattype_partial_melting_mantle is mat.mattype_meltable (an old key names its "
         "successor).\n")

        ("fluid_source.gaussian_rate", opt::value<double>(&p.bc.gaussian_rate)->default_value(0.0),
         "Prescribed conversion point source, a test harness of the phase-change plumbing "
         "(doc/dev/compaction-flow-melting.md): peak rate Gamma_v [1/s] of a Gaussian ball (melting > "
         "0). Two-sided: porosity source Gamma_v (ledger led_source) plus the pf source "
         "Gamma_v*(r_rho - 1)/S_f, r_rho = rho0[mattype_ref]/fluid_rho0 (melting rock "
         "pressurizes); it feeds the compaction_dphi_frac cap. Requires "
         "control.porosity_evolution_option = 3. 0 (default) = off.\n")
        ("fluid_source.gaussian_x", opt::value<double>(&p.bc.gaussian_x)->default_value(0.5),
         "Conversion-source center x as a fraction of xlength [0, 1]. Default 0.5.\n")
        ("fluid_source.gaussian_y", opt::value<double>(&p.bc.gaussian_y)->default_value(0.5),
         "Conversion-source center y as a fraction of ylength [0, 1] (3D only). Default 0.5.\n")
        ("fluid_source.gaussian_z", opt::value<double>(&p.bc.gaussian_z)->default_value(0.5),
         "Conversion-source center z as a fraction of zlength FROM THE BOTTOM [0, 1] "
         "(porosity_blob_z_center convention). Default 0.5.\n")
        ("fluid_source.gaussian_radius", opt::value<double>(&p.bc.gaussian_radius)->default_value(0.05),
         "Conversion-source Gaussian sigma as a fraction of zlength. Default 0.05.\n")
        ("fluid_source.gaussian_start_in_yr", opt::value<double>(&p.bc.gaussian_start_in_yr)->default_value(0.0),
         "Conversion source switches ON at model time t0 [yr]. Default 0.\n")
        ("fluid_source.gaussian_end_in_yr", opt::value<double>(&p.bc.gaussian_end_in_yr)->default_value(1.0e30),
         "Conversion source switches OFF at model time t1 [yr]. Default 1e30 (never).\n")
        ("fluid_source.melt_time_in_yr", opt::value<double>(&p.bc.melt_time_in_yr)->default_value(1.0e4),
         "fluid_source.melting_law: relaxation time [yr] of melting toward the law's equilibrium "
         "(katz: Gamma_v = (F - m)*M/(rho_s*tau)), integrated "
         "exactly, so tau <= dt is stable (tau -> 0 = equilibrium melting). Keep total "
         "production at most a few x the background segregation flux (1e6 in the Katz tiny pin). "
         "The 1e4 default is a Katz placeholder.\n")
        ("fluid_source.has_freezing", opt::value<bool>(&p.bc.has_freezing)->default_value(true),
         "fluid_source.melting_law: melt freezes (katz: consolidation in subsolidus rock). "
         "no = melting only; fluid_source.freeze_time_in_yr, fluid_source.melt_porosity_floor and "
         "mat.mattype_solidified_melt are then inert. Default yes.\n")
        ("fluid_source.freeze_time_in_yr", opt::value<double>(&p.bc.freeze_time_in_yr)->default_value(0.0),
         "fluid_source.melting_law: relaxation time [yr] of freezing (phi_eq < phi); melt_time_in_yr "
         "covers melting. Melt in subsolidus rock crystallises fast, so a shorter time keeps "
         "risen melt from piling under the solidus. katz consolidates only subsolidus rock (F = "
         "0), down to fluid_source.melt_porosity_floor; a lid drained to k = 0 "
         "is a dead end that fills until it breaks, so size the source against the floor's Darcy "
         "throughput. <= 0 (default) = melt_time_in_yr. DEV(tried, 2026-09-23): one tau for "
         "both directions detonated a 1-Myr run (doc/dev/compaction-flow.md, melt-freeze-tau).\n")
        ("fluid_source.melt_porosity_floor", opt::value<double>(&p.bc.melt_porosity_floor)->default_value(0.0),
         "fluid_source.melting_law: freezing stops at this porosity, so a frozen lid keeps its "
         "permeability. Acts on the freezing sink only; unlike mat.porosity_min it creates no "
         "melt. Must be < 1. Default 0 = freeze to zero.\n")
        ("fluid_source.melt_porosity_ceiling", opt::value<double>(&p.bc.melt_porosity_ceiling)->default_value(1.0),
         "fluid_source.melting_law: melting stops at this porosity (the excess stays solid); "
         "melting and freezing pass the transport bounds "
         "mat.porosity_min/max. Must be in (melt_porosity_floor, 1]. Default 1 = the law's equilibrium alone.\n")
        ("fluid_source.latent_heat", opt::value<double>(&p.bc.latent_heat)->default_value(4.0e5),
         "fluid_source.melting_law: latent heat of fusion L [J/kg]: the melted mass "
         "rho0[mattype_ref]*Gamma_v*dt absorbs L (freezing releases it) through the nodes' heat "
         "capacity, booked in .compaction heat_rock (== L*rho_s*led_rock), so melting cools the source. "
         "Requires has_thermal_diffusion. 0 = off. Default 4e5 (basaltic melt, 3-5e5 J/kg).\n");
    cfg.add_options()
        ("sim.modelname", opt::value<std::string>(&p.sim.modelname),
         "Prefix for the output files")

        ("sim.max_steps", opt::value<int>(&p.sim.max_steps),
         "Max. number of time steps. The run ends on this step and writes a frame of its last step "
         "(see sim.is_waiting_for_full_window).")
        ("sim.max_time_in_yr", opt::value<double>(&p.sim.max_time_in_yr),
         "Max. time (in years). The run ends on the first step past it and writes a frame of its "
         "last step (see sim.is_waiting_for_full_window).")
        ("sim.output_step_interval", opt::value<int>(&p.sim.output_step_interval),
         "Output step interval; 0 writes no frames by step, as when unset")
        ("sim.output_time_interval_in_yr", opt::value<double>(&p.sim.output_time_interval_in_yr),
         "Output time interval (in years)")
        ("sim.info_display_step_interval", opt::value<int>(&p.sim.info_display_step_interval)->default_value(0),
         "Step interval for showing model status on screen.\n"
         " 0: use default (= 100 * mesh.quality_check_step_interval).\n"
         ">0: rounded up to a multiple of mesh.quality_check_step_interval.")
        ("sim.has_runtime_info_display", opt::value<bool>(&p.sim.has_runtime_info_display)->default_value(true),
         "Print the .manifest's sections on screen at run start, one line each,\n"
         "[build] then [runtime]. On by default: it is the start-of-run report every\n"
         "run printed before this option. The .manifest is written regardless.")
        ("sim.info_display_fields", opt::list()
             ->default_value("[step, time, vmax, min_q, wt]"),
         info_fields_help.c_str())

        ("sim.restarting_from_modelname", opt::value<std::string>(&p.sim.restarting_from_modelname),
         "Prefix of the frame files to restart from.")
        ("sim.restarting_from_frame", opt::value<int>(&p.sim.restarting_from_frame),
         "Which frame to restart from? Every frame holds the checkpoint data a restart needs.")
        ("sim.is_restarting", opt::value<bool>(&p.sim.is_restarting)->default_value(false),
         "Restart from a frame?")

        ("sim.has_compaction_probe", opt::value<bool>(&p.sim.has_compaction_probe)->default_value(false),
         "Compaction-flow per-step probe log: append one CSV line per mechanical step to "
         "<modelname>.probe for the element whose centroid is nearest (sim.compaction_probe_x * "
         "xlength, -sim.compaction_probe_z * zlength), to resolve compaction-flow transients the frame cadence "
         "undersamples (e.g. tau_b = zeta/K, benchmark T1.4). For short benchmark runs.\n")
        ("sim.compaction_probe_x", opt::value<double>(&p.sim.compaction_probe_x)->default_value(0.5),
         "Probe x position as a fraction of xlength [0,1]; default 0.5.\n")
        ("sim.compaction_probe_z", opt::value<double>(&p.sim.compaction_probe_z)->default_value(0.5),
         "Probe depth as a fraction of zlength [0,1] (0 = surface); default 0.5.\n")
        ("sim.has_marker_output", opt::value<bool>(&p.sim.has_marker_output)->default_value(true),
         "Output the markers in every frame? With no, no frame holds them, so the run cannot "
         "restart.")
        ("sim.has_separate_marker_file", opt::value<bool>(&p.sim.has_separate_marker_file)->default_value(false),
         "Write the markers of a frame into their own file, modelname.marker.NNNNNN.vtkhdf, beside the mesh in "
         "modelname.save.NNNNNN.vtkhdf? With no, the frame holds them. A restart reads the markers from the "
         "frame that holds them or from its marker file, whatever this switch is. Every frame "
         "holds a random id of its write, and its marker file the same, so a restart refuses a marker "
         "file of any other write; the marker properties may be edited before a restart.")
        ("sim.has_derived_fields", opt::value<bool>(&p.sim.has_derived_fields)->default_value(false),
         "Output the fields that sim.derived_fields lists? With no, a frame holds none of them, and "
         "2vtk.py -u can add them later, except heat-flux, darcy-flux and reference-pressure.")
        ("sim.derived_fields", opt::list()->default_value("[initial-position, invariants, tensor-components]"),
         "Fields calculated from the frame's other fields, to output with them when sim.has_derived_fields "
         "= yes: a list '[name, name, ...]', '[]' for none. The names take hyphens. The default is what "
         "2vtk.py calculates without -p or -melt.\n"
         "initial-position: horizon (each node's initial depth coordinate), location_x and, in 3D, location_y.\n"
         "invariants: strain I and II, stress I and II, strain-rate II log10, and effective viscosity "
         "(stress II / strain-rate II, twice the viscosity of a viscous element).\n"
         "tensor-components: each component of strain-rate, strain and stress as a scalar field (\"stress XX\", ...).\n"
         "principal-stress: s1 and s3, the principal vectors of the deviatoric stress.\n"
         "heat-flux: \"heat flux\", the conductive heat flux vector of each element, -k grad(T), in W/m^2.\n"
         "darcy-flux: \"darcy flux\", the Darcy volume flux vector of each element at the frame's state, "
         "in m/s: -(k kr/mu_f)(grad p + rho_f g e_z), z up, with the permeability tensor. "
         "With control.fluid_mass_option=1, rho_f is the element mean of the nodal densities from the "
         "equation of state. Otherwise it is the reference density, adjusted for temperature with "
         "control.has_darcy_thermal_buoyancy. Requires control.has_hydraulic_diffusion.\n"
         "reference-pressure: \"reference pressure\", ref_pressure() at each element centroid of the frame, "
         "below the frame's surface as control.ref_pressure_option says, with the water of "
         "bc.has_water_loading: the background the initial stress starts from, at the frame's state. "
         "The overpressure is -(stress I) minus it, as the stress is tension positive.\n"
         "Where a frame holds averaged fields, these fields use the averaged stress and strain rate.\n"
         "The initial position and the components are HDF5 virtual datasets of a column of coord0 or of the "
         "tensor, which add no data to the frame.")
        ("sim.has_output_during_remeshing", opt::value<bool>(&p.sim.has_output_during_remeshing)->default_value(false),
         "Output immediately before and after remeshing? A run restarts from these frames too.")
        ("sim.is_outputting_averaged_fields", opt::value<bool>(&p.sim.is_outputting_averaged_fields)->default_value(true),
         "Output time-averaged (smoothed) field variables or not. These fields are: velocity, strain rate, "
         "plastic strain rate and stress.\n"
         "no: output instantaneous fields only. The velocity and strain-rate might oscillate temporally.\n"
         "yes: also output them averaged over mesh.quality_check_step_interval time steps, as \"velocity "
         "averaged\", \"strain-rate averaged\", \"plastic strain-rate averaged\" and \"stress averaged\". "
         "The frame before a remesh holds the averages of the window that ends on its step, the frame "
         "after it those averages carried to the new mesh as the fields are, and a restart's first "
         "frame those of the frame it read. A frame with none (a run's first frame, a remesh's frames "
         "without them, a frame that no full window precedes) holds the step's own fields under "
         "these names. With mesh.quality_check_step_interval = 1, no frame holds them. Regular frames "
         "come only on mesh checks (see sim.is_waiting_for_full_window).\n")
        ("sim.is_waiting_for_full_window", opt::value<bool>(&p.sim.is_waiting_for_full_window)->default_value(false),
         "With averaged fields, whether frames wait for a mesh check that ends a full averaging "
         "window.\n"
         "no: the regular frames come on schedule, and the run ends at sim.max_steps or on the first "
         "step past sim.max_time_in_yr. A frame that no full window precedes (after a restart "
         "between mesh checks, or a run's last frame between mesh checks) holds the step's own "
         "fields under the averaged names.\n"
         "yes: a regular frame due before the first full window after a restart between mesh checks "
         "waits for it, and the run goes on past its limit to the first mesh check that ends a full "
         "window, which may be a window or more later. Every regular frame then holds averages. A "
         "restart with the same limits from the last frame of a run with this switch on runs no step.\n"
         "No effect without averaged fields.")
        // For rate-and-state + earthquake output control
        ("sim.earthquake_output_step_interval", opt::value<int>(&p.sim.earthquake_output_step_interval)->default_value(50),
         "Output step interval while earthquake mode is active.")
        ("sim.earthquake_start_factor", opt::value<double>(&p.sim.earthquake_start_factor)->default_value(5.0),
         "Earthquake start threshold factor: vmax > factor * max_vbc_val.")
        ("sim.earthquake_end_factor", opt::value<double>(&p.sim.earthquake_end_factor)->default_value(2.0),
         "Earthquake end threshold factor: vmax < factor * max_vbc_val.")
        ("sim.seismic_moment_calculate_output", opt::value<bool>(&p.sim.seismic_moment_calculate_output)->default_value(false),
         "If true, the seismic moment, sum of 2 G V times the plastic-strain increment over\n"
         "all elements, is accumulated during earthquake mode and written with Mw at its end.\n"
         "In 2D V is the element area and M0 is per unit length out of the plane, without Mw.")
        ("sim.hdf5_compression_level", opt::value<int>(&p.sim.hdf5_compression_level)->default_value(4),
            "HDF5 compression level (0-9). 0: no compression; 9: max. compression. \n"
            "A higher compression level could slow down the output speed.")
        ;

    cfg.add_options()
        ("monitor.enabled", opt::value<bool>(&p.monitor.enabled)->default_value(false),
         "Enable point-based generic monitoring output?")
        ("monitor.step_interval", opt::value<int>(&p.monitor.step_interval)->default_value(10),
         "Monitoring output step interval.")
        ("monitor.num_points", opt::value<int>(&p.monitor.num_points)->default_value(0),
         "Number of monitoring query points.")
        ("monitor.points_x", opt::list()->default_value("[]"),
         "Monitoring x coordinates array '[x0, x1, ...]'.")
        ("monitor.points_y", opt::list()->default_value("[]"),
         "Monitoring y coordinates array '[y0, y1, ...]' (3D; in 2D, used as monitor.points_z when that is not given).")
        ("monitor.points_z", opt::list()->default_value("[]"),
         "Monitoring z coordinates array '[z0, z1, ...]' (2D second coordinate or 3D third coordinate).")
        ("monitor.points_unit", opt::value<std::string>(&p.monitor.points_unit)->default_value("m"),
         "Unit of monitor.points_x/z in 2D, or monitor.points_x/y/z in 3D: mm, cm, m, km.")
        ("monitor.point_type", opt::value<std::string>()->default_value("particle"),
         "Each point follows the material through deformation, remeshing and restart. particle: values "
         "interpolated at the point; grid: values of the node and element nearest it.")
        ("monitor.remesh_output", opt::value<std::string>()->default_value("before"),
         "Rows at a remesh, marked in the last CSV column, row. before: the state before each remesh "
         "(row 1) unless that step already has a regular row (row 0); both: also the remapped state "
         "after it (row 2).")
        ("monitor.output_prefix", opt::value<std::string>(&p.monitor.output_prefix)->default_value("monitor"),
         "Prefix of monitoring output files.")
        ("monitor.write_header", opt::value<bool>(&p.monitor.write_header)->default_value(true),
         "Write CSV header row for monitoring outputs?")
        ("monitor.output_coord", opt::value<bool>(&p.monitor.output_coord)->default_value(true),
         "Output node coordinate columns.")
        ("monitor.output_velocity", opt::value<bool>(&p.monitor.output_velocity)->default_value(true),
         "Output node velocity columns.")
        ("monitor.output_force", opt::value<bool>(&p.monitor.output_force)->default_value(false),
         "Output node force columns.")
        ("monitor.output_temperature", opt::value<bool>(&p.monitor.output_temperature)->default_value(false),
         "Output node temperature.")
        ("monitor.output_pore_pressure", opt::value<bool>(&p.monitor.output_pore_pressure)->default_value(false),
         "Output node pore pressure.")
        ("monitor.output_bcflag", opt::value<bool>(&p.monitor.output_bcflag)->default_value(false),
         "Output node boundary-flag value.")
        ("monitor.output_stress", opt::value<bool>(&p.monitor.output_stress)->default_value(false),
         "Output element stress components.")
        ("monitor.output_strain", opt::value<bool>(&p.monitor.output_strain)->default_value(false),
         "Output element strain components.")
        ("monitor.output_strain_rate", opt::value<bool>(&p.monitor.output_strain_rate)->default_value(false),
         "Output element strain-rate components.")
        ("monitor.output_plastic_strain", opt::value<bool>(&p.monitor.output_plastic_strain)->default_value(false),
         "Output element plastic strain.")
        ("monitor.output_plastic_strain_rate", opt::value<bool>(&p.monitor.output_plastic_strain_rate)->default_value(false),
         "Output element plastic strain-rate.")
        ("monitor.output_radiogenic_source", opt::value<bool>(&p.monitor.output_radiogenic_source)->default_value(false),
         "Output element radiogenic source.")
        ("monitor.output_density", opt::value<bool>(&p.monitor.output_density)->default_value(false),
         "Output element density.")
        ("monitor.output_mesh_quality", opt::value<bool>(&p.monitor.output_mesh_quality)->default_value(false),
         "Output element mesh quality.")
        ("monitor.output_viscosity", opt::value<bool>(&p.monitor.output_viscosity)->default_value(false),
         "Output element viscosity.")
        ("monitor.output_material", opt::value<bool>(&p.monitor.output_material)->default_value(false),
         "Output element material index.")
        ("monitor.output_dynamic_friction", opt::value<bool>(&p.monitor.output_dynamic_friction)->default_value(false),
         "Output dynamic friction value.")
        ("monitor.output_state_variable", opt::value<bool>(&p.monitor.output_state_variable)->default_value(false),
         "Output state variable value.")
        ;

    cfg.add_options()
        ("mesh.meshing_option", opt::value<int>(&p.mesh.meshing_option)->default_value(1),
         "How to create the new mesh?\n"
         "1: rectangular box with roughly uniform resolution\n"
         "2: rectangular box with rectangular zone of refined resolution\n"
         "90: read the bounding polygon from a .poly file\n"
         "91: same as 90, but the max. element size is normalized with resolution.\n"
         "95: read the mesh from from a .exo file\n"
         )
        ("mesh.meshing_elem_shape", opt::value<int>(&p.mesh.meshing_elem_shape)->default_value(0),
         "Mesh layout. 0: unstructured triangles (2D) or tetrahedra (3D); 1: regular rectangular "
         "cells split into triangles/tetrahedra; 2: equilateral triangles (2D) or a regular "
         "tetrahedral layout (3D). All solver elements are simplices.")
        ("mesh.meshing_verbosity", opt::value<int>(&p.mesh.meshing_verbosity)->default_value(-1),
         "Screen output of meshing and remeshing. -1: no stage log (default). 0: the stage log "
         "([metric], [collapse], [freeze], [unfreeze], [require], [corner], [mmg], "
         "[restore], [GPU mem] lines: what a remesh re-sized, collapsed, froze, freed and restored) "
         "and the mesher's standard report. 1-3: Triangle/TetGen -V levels on top, for the initial "
         "mesh. Warnings print at every level.")
        ("mesh.tetgen_optlevel", opt::value<int>(&p.mesh.tetgen_optlevel)->default_value(3),
         "Optimization level for tetgen. 0: no optimization; 1: multiple edge filps; 2: 1 & free vertex deletion; 3: 2 & new vertex insertion. High optimization level could slow down the speed of mesh generation. For the 3D initial mesh only.")

        ("mesh.xlength", opt::value<double>(&p.mesh.xlength)->required(),
         "Length of x (in meters)")
        ("mesh.ylength", opt::value<double>(&p.mesh.ylength)->required(),
         "Length of y (in meters), for 3D only")
        ("mesh.zlength", opt::value<double>(&p.mesh.zlength)->required(),
         "Length of z (in meters)")

        ("mesh.resolution", opt::value<double>(&p.mesh.resolution)->required(),
         "Spatial resolution (in meters)")
        ("mesh.smallest_size", opt::value<double>(&p.mesh.smallest_size)->default_value(0.01),
         "The size of smallest element relative to an element with typical resolution. It sets the "
         "tiny-element remesh trigger smallest_vol = smallest_size * sizefactor * resolution^NDIMS "
         "(sizefactor 0.433 in 2D, 0.118 in 3D: a unit-edge equilateral element's measure) and two "
         "lengths, hmin = smallest_size^(1/NDIMS) * resolution and min_dist = (smallest_size * "
         "sizefactor)^(1/NDIMS) * resolution. hmin is, with MMG in 2D, the boundary-segment length "
         "below which a remesh merges the segment's two nodes (never a domain corner), and the "
         "necking-stop distance of remeshing_option 1 and 13 (see remeshing_option). With "
         "options 1 and 13 a remesh removes the nodes off a restored boundary that lie past it "
         "or within min_dist of it; at a receiving wall, option 13 gives the side profile to new "
         "material up to min_dist inland of the old wall. It also sets MMG's size floors "
         "(see mmg_remesh_defensive_tiny_ratio).")
        ("mesh.largest_size", opt::value<double>(&p.mesh.largest_size)->default_value(30),
         "The size of largest element relative to an element with typical resolution, which also "
         "caps the coarse zone of a meshing_option = 2 mesh. It also sets MMG's maximum edge "
         "length, hmax = largest_size^(1/NDIMS) * resolution")
        // for 2D only
        ("mesh.min_angle", opt::value<double>(&p.mesh.min_angle)->default_value(32.),
         "Min. angle of the initial mesh's triangles (in degrees), for 2D only. Finite and at most 34: "
         "above it Triangle's refinement need not end. A nonpositive value turns the bound off.")
        ("mesh.max_steiner_factor", opt::value<double>(&p.mesh.max_steiner_factor)->default_value(30.),
         "Cap on the number of Steiner points Triangle may insert while meshing the initial mesh, "
         "expressed as a multiple of the number of input nodes (2D only). This bounds the "
         "pathological, non-terminating segment splitting that Triangle can enter when two "
         "boundary segments meet at a very small angle, which would otherwise spin forever and "
         "exhaust memory. The cap is far above any healthy mesh, so normal meshing is unaffected. "
         "Set <= 0 to disable the cap (Triangle default: unlimited).")
        // for 3D only
        ("mesh.min_tet_angle", opt::value<double>(&p.mesh.min_tet_angle)->default_value(22.),
         "Min. dihedral angle of the initial mesh's tetrahedra (in degrees), 3D only. "
         "Must be finite. With mesh.max_ratio > 0, the angle must be in [0, 45).")
        ("mesh.max_ratio", opt::value<double>(&p.mesh.max_ratio)->default_value(2.),
         "Max. radius / length ratio of the initial mesh's tetrahedra, for 3D only. A finite nonpositive "
         "value turns the bound off. A positive value must be finite and at least 1.2.")

        // for meshing_option = 2 only
        /* read the value as string, then parse as two numbers later */
        ("mesh.refined_zonex", opt::list()->default_value("[0.4, 0.6]"),
         "Refining portion of xlength ([d0,d1]; 0<=d0<=d1<=1), for meshing_option=2 only")
        ("mesh.refined_zoney", opt::list()->default_value("[0.4, 0.6]"),
         "Refining portion of ylength ([d0,d1]; 0<=d0<=d1<=1), for meshing_option=2 only, for 3D only")
        ("mesh.refined_zonez", opt::list()->default_value("[0.8, 1]"),
         "Refined depth interval [d0,d1] as fractions of zlength measured downward from the top "
         "(0 <= d0 <= d1 <= 1); meshing_option=2 only.")

        // for meshing_option = 90 only
        ("mesh.poly_filename", opt::value<std::string>(&p.mesh.poly_filename)->default_value("mesh.poly"),
         "Input polygon filename for meshing_option=90 or 91. Triangle .poly format in 2D; "
         "TetGen .poly format in 3D. Region attributes select materials when "
         "ic.mattype_option=0. Point attributes, point boundary markers and holes are not "
         "supported. Also supply mesh.xlength, mesh.ylength and mesh.zlength.")

        // for meshing_option = 95 only
        ("mesh.exo_filename", opt::value<std::string>(&p.mesh.exo_filename)->default_value("mesh.exo"),
         "Filename of the input polygon, for meshing_option=95 only.\n"
         "Meshing software like Trelis is supposed to be used for creating a mesh in the ExodusII format.\n"
         "Limitation: Only box-like domains with six sides are supported.\n"
         "Users still need to provide these parameters: mesh.xlength, mesh.ylength, and mesh.zlength.")

        ("mesh.quality_check_step_interval", opt::value<int>(&p.mesh.quality_check_step_interval)->default_value(100),
         "How often to check mesh quality?")
        ("mesh.min_quality", opt::value<double>(&p.mesh.min_quality)->default_value(0.4),
         "Min. mesh quality before remeshing (between 0 and 1)")
        ("mesh.max_boundary_distortion", opt::value<double>(&p.mesh.max_boundary_distortion)->default_value(0.25),
         "Max. distance of boundary distortion before remeshing (in unit of mesh.resolution).")

        ("mesh.remeshing_option", opt::value<int>(&p.mesh.remeshing_option)->default_value(0),
         "How to deal with the boundaries during remeshing?\n"
         " 0: no modification on any boundary.\n"
         " 1: move all bottom nodes to initial depth and delete the side-wall nodes left just "
         "above or below it; other boundaries are intact.\n"
         "12: move all x0 (left) wall nodes to the x of the wall's top corner and delete the "
         "nodes left outside, other boundaries are intact. For a wall pushed over a fixed bottom "
         "with its push tapered toward it (vbc_x0 = 3 with bottom_shear_zone_thickness), whose "
         "foot lags its top. 2D only on an unstructured mesh (meshing_elem_shape = 0); a uniform "
         "mesh treats it as 0.\n"
         "13: move all bottom and side-wall nodes (left/right; also front/back in 3D) to initial "
         "dimensions, and give material entering through a side wall the structure recorded at that "
         "wall (its side profile). A wall receives while its nodes drift inward between remeshes (by "
         "any amount when its vbc at the remesh is inflow, else by more than min(1e-3, "
         "max_boundary_distortion) * resolution). It keeps the column (2D) or wall face (3D) "
         "recorded when it started receiving (at run start when its vbc is inflow, else at the first "
         "remesh at which it receives), and drops it when it neither receives nor has an inflow vbc. "
         "Incoming material gets the recorded temperature, layering, radiogenic source, coord0 "
         "reference and zero strain at its depth below the wall's top point less the rise surface "
         "processes gave it, and in 3D at its along-strike position (a point off the recorded face "
         "takes the values of the face's nearest point). A deposit on the wall top gets the profile "
         "top's values. Markers a remesh creates in an element at the wall take the layering at the "
         "element's centroid and time 0; in an element centred in the deposit, mattype_sediment and the "
         "time of a sediment marker of the element, else the remesh time. Temperatures are not "
         "re-conducted under a risen surface, so they can differ from the domain beside the wall by "
         "up to the near-surface temperature gradient times the rise. On an unstructured mesh, a "
         "Triangle/TetGen initial mesh first gets its "
         "restored-wall elements refined to ~resolution, whatever use_mmg_init says (in 3D under "
         "mattype_option 0 this can move a regional-attribute boundary inside the wall band), and "
         "every remesh caps the size target at every restored-wall node at resolution (see "
         "mmg_aniso_wall_ratio), so the walls can carry more elements than the cfg's sizes give.\n"
         "Options 1 and 13 reset an insulated bottom to the highest initial basal temperature. "
         "Initial temperature options 4 and 5 keep a free bottom. With conservative temperature "
         "remapping, a specified remesh_bottom_temperature also keeps an insulated bottom free.\n"
         "On an unstructured mesh (meshing_elem_shape = 0), options 1 and 13 stop the run at a "
         "remesh (exit 42) when a top-surface node is within smallest_size^(1/NDIMS) * resolution "
         "of the restored bottom, or below it: the domain has necked through.\n")

        ("mesh.conservative_plstrain_remap", opt::value<bool>(&p.mesh.conservative_plstrain_remap)->default_value(false),
         "Experimental overlap-weighted transfer of accumulated plastic strain as a cell average. "
         "New volume outside the old mesh has zero accumulated plastic strain, including side-profile inflow.\n")

        ("mesh.conservative_radiogenic_remap", opt::value<bool>(&p.mesh.conservative_radiogenic_remap)->default_value(false),
         "Experimental overlap-weighted transfer of radiogenic power per unit volume. "
         "At a single flat receiving wall with uniform material and volumetric heating, its "
         "added volume uses the wall material density and source. Other uncovered volume "
         "inherits the interpolated or restored source and the receiving cell density. "
         "Specific heating is recovered using the new density.\n")

        ("mesh.conservative_temperature_remap", opt::value<bool>(&p.mesh.conservative_temperature_remap)->default_value(false),
         "Experimental overlap-based sensible heat remapping relative to 273 K. Each cell's heat "
         "defect is offered to its free vertices and then to the free vertices of adjacent cells. "
         "The correction includes the heat of surviving cells that share these nodes. Added volume "
         "uses the prescribed inlet heat or the interpolated temperature after boundary restoration. "
         "The 273 K datum is the material density reference and gives zero sensible heat there. "
         "For a small relative increase in heat capacity at fixed sensible heat, the temperature "
         "anomaly (T - 273 K) decreases by about the same fraction. Enable "
         "mesh.conservative_material_remap to reduce capacity changes caused by shifts in material "
         "composition. With mat.alpha, heat capacity uses the corrected cell temperature. The remap reports "
         "heat residuals left by temperature bounds or fixed nodes.\n")

        ("mesh.remesh_bottom_material", opt::value<int>(&p.mesh.remesh_bottom_material)->default_value(-1),
         "Experimental material index for volume added beneath the old bottom by remeshing options 1 "
         "and 13. Applies to the enabled conservative radiogenic, material and temperature remaps, using the "
         "restored bottom temperature and mat.radiogenic_heat_prod. A prescribed side inlet takes precedence at "
         "its shared corner. -1 uses the receiving cell convention. Material markers follow their "
         "existing transfer and replenishment rules.\n")

        ("mesh.conservative_material_remap", opt::value<bool>(&p.mesh.conservative_material_remap)->default_value(false),
         "Experimental overlap transfer of cell material volume fractions for constitutive properties. "
         "Each donor cell that holds more than one material is cut by planes into one region per "
         "material (nested dissection, at most 9 materials per cell), with normals fitted to the "
         "fractions of the cells that share a vertex (LVIRA), so that a contact stays about one cell "
         "wide. Added volume uses the prescribed flat inlet material where available and the replenished "
         "marker fractions elsewhere. Hydraulic runs transfer pore and solid material volumes together. "
         "A phase change moves each converted marker's share of its material's volume in its cell; "
         "volume of a material with no markers in a cell does not convert. Surface deposition adds "
         "mat.mattype_sediment to the solid of the cell it enlarges, and erosion removes a cell's "
         "volume at its composition. Under MPI with surface_process_option 1, root then processes "
         "the surface at every step.\n")

        ("mesh.force_balanced_stress_remap", opt::value<bool>(&p.mesh.force_balanced_stress_remap)->default_value(false),
         "Experimental correction of the overlap-weighted stress in a dry explicit run. "
         "The force target is the interpolated old nodal acceleration times the new nodal mass. "
         "On free velocity components the solver removes the force residual along allowed rigid "
         "motions. Newton minimizes the volume-weighted squared Frobenius norm of the stress "
         "change, the same tensor norm used by the yield projection. This keeps the transfer "
         "metric independent of the constitutive stiffness. The solve enforces the remaining "
         "force target and, for plastic rheologies, the Mohr-Coulomb and tension yield limits. "
         "Rate-and-state strength uses the transferred friction coefficient. Volume outside the "
         "old mesh starts with the default stress remap. The correction starts on patches of "
         "rebuilt cells. A patch that misses its force target can add up to three layers of cells "
         "sharing patch nodes. The log reports any remaining mismatch and the rigid-mode residual. "
         "Not with compaction flow (control.porosity_evolution_option = 3).\n")

        ("mesh.remesh_bottom_temperature", opt::value<double>(&p.mesh.remesh_bottom_temperature)->default_value(std::numeric_limits<double>::quiet_NaN()),
         "Temperature in K of material added beneath the old bottom. Requires conservative_temperature_remap "
         "and remesh_bottom_material. "
         "This input replaces the bottom temperature reset "
         "and supplies the heat of the added material. Fixed temperature boundary conditions still apply.")
        ("mesh.remesh_bottom_reference_depth", opt::value<double>(&p.mesh.remesh_bottom_reference_depth)->default_value(std::numeric_limits<double>::quiet_NaN()),
         "Reference depth in metres, positive downward from z=0, of remesh_bottom_temperature. "
         "When set, integrate the adiabat with the inlet material's alpha and heat capacity. "
         "Omit for a uniform inlet temperature.")

        ("mesh.mmg_remesh_active_plstrain", opt::value<double>(&p.mesh.mmg_remesh_active_plstrain)->default_value(0.01),
         "Conservative MMG remeshing (always on): a remesh keeps quiet elements as they are "
         "(frozen) and rebuilds the rest. This key is the plastic-strain increment since the last "
         "remesh above which an element is refined: MMG may split it (not along an edge it shares "
         "with a frozen, MMG-required element) but keeps its existing nodes, so the band's plastic "
         "strain is "
         "carried verbatim. Distorted or tiny elements are repaired with node motion (see "
         "mmg_remesh_defensive_quality_ratio and mmg_remesh_defensive_tiny_ratio), and so is the "
         "mesh that restoring a boundary squashed or collapsed or that merging a short boundary "
         "segment (see smallest_size) reshaped. Elements far "
         "from their size target are freed (see mmg_remesh_size_recovery_ratio), as is the band beside "
         "a receiving or outward-drifting restored wall (remeshing_option 13). Boundary nodes stay "
         "pinned except the free-surface nodes a surface process moves by more than 1% of resolution "
         "per remesh interval (2D only, surface_process_option 1 or 102), the off-bottom nodes of "
         "unrestored side walls and slant boundaries, the nodes of repaired elements and the band "
         "nodes off an outward-drifting restored wall. Keep it > "
         "0: at 0, incidental yielding makes quiet far-field elements splittable at every remesh. "
         "Default 0.01, heuristic: above the increment of incidental yielding, below a localizing "
         "band's increment over a remesh interval.")
        ("mesh.mmg_remesh_defensive_tiny_ratio", opt::value<double>(&p.mesh.mmg_remesh_defensive_tiny_ratio)->default_value(1.5),
         "Gap, in element measure, between the tiny-element remesh trigger smallest_vol (see "
         "smallest_size) and the smallest elements MMG builds (meshing_elem_shape = 0; "
         "remeshing and MMG-built initial meshes). MMG's minimum edge length is hmin * "
         "ratio^(1/NDIMS) (hmin: see smallest_size), so MMG aims to build every element at "
         "smallest_vol * ratio or more, which must shrink by this factor before it re-triggers, and "
         "a remesh rebuilds any element below "
         "smallest_vol * ratio. The ratio also sets MMG's metric floor one step higher, hmin * "
         "ratio^(2/NDIMS) (at most MMG's hmax), and the post-remesh quality gate at smallest_vol * "
         "sqrt(ratio). Must be >= 1 (at 1 a just-remeshed element re-triggers under any "
         "compression); a ratio at or above largest_size / smallest_size is capped just below it, "
         "with a warning. Default 1.5 (a 2/3 measure gap), heuristic.")
        ("mesh.mmg_remesh_defensive_quality_ratio", opt::value<double>(&p.mesh.mmg_remesh_defensive_quality_ratio)->default_value(1.5),
         "MMG remeshing repairs (unfreezes, with its nodes movable except where disjoint material "
         "bodies meet) every element of quality below "
         "min_quality * this ratio, so a marginal element is rebuilt before it crosses the "
         "min_quality remesh trigger instead of triggering another remesh a few steps later. The "
         "trigger itself stays at min_quality. Must be finite and >= 1 (1: repair only below the trigger). "
         "Default 1.5, heuristic.")
        ("mesh.mmg_remesh_size_recovery_ratio", opt::value<double>(&p.mesh.mmg_remesh_size_recovery_ratio)->default_value(1.4),
         "Size recovery in MMG remeshing. A quiet element (e.g. one that entered at ~resolution "
         "through a restored inflow wall and advected inland) is freed to coarsen when it is finer "
         "by more than this factor than the gradation envelope, the smallest size MMG's gradation "
         "(hgrad) allows there given every intentionally fine size target; an element at least 2x "
         "its own plastic-strain size target is freed to split. Neither frees an element refined for "
         "plastic-strain growth (mmg_remesh_active_plstrain), one on the top surface, one at a "
         "material interface (by its own and its neighbours' markers) or one within 4 rings of a "
         "restored wall that receives no material, and neither unpins a restored-wall or bottom "
         "node; the remesh log's '[unfreeze] size recovery' line counts the top-surface, interface "
         "and wall-band skips. On a moving "
         "mesh, a Triangle/TetGen initial mesh also gets the 2x split in its weak zone before any "
         "field exists, except on a top-surface node or a region boundary ('[weakzone]' log lines). "
         "0 disables all three; otherwise must be finite and > 1 (a margin against re-freeing the legal size "
         "transition). Default 1.4 ~ sqrt(2) in edge length (one 2D bisection level), heuristic.")
        ("mesh.mmg_size_trigger_frac", opt::value<double>(&p.mesh.mmg_size_trigger_frac)->default_value(0.0),
         "Metric-size remesh trigger: fire a remesh (return code 4, only when the quality, "
         "distortion and tiny checks pass) when more than max(32, frac * nelem) elements exceed "
         "mmg_size_trigger_ratio x their metric target, the target R5 size recovery uses; a "
         "top-surface element counts only where R8 or R9 can split it. Guards: the holdoff "
         "mmg_size_trigger_holdoff_yr (at least 5 quality-check intervals), and a progress guard "
         "that suppresses the trigger, with one warning, while a fired remesh left more than 70% "
         "of its count. 0 (default) = off.")
        ("mesh.mmg_size_trigger_ratio", opt::value<double>(&p.mesh.mmg_size_trigger_ratio)->default_value(2.0),
         "Oversized threshold of mmg_size_trigger_frac and of R9 (mmg_metric_refine_phi): an "
         "element counts when its size exceeds ratio x its nodal metric target. The default 2.0 "
         "is R5's oversized-split threshold. Must be >= 1.5 when either is on: below that, MMG's "
         "output scatter around a fresh remesh re-crosses it at once (remesh storm).")
        ("mesh.mmg_size_trigger_holdoff_yr", opt::value<double>(&p.mesh.mmg_size_trigger_holdoff_yr)->default_value(3000.0),
         "Minimum model time [yr] between any remesh and a metric-size or melt-change trigger "
         "fire. A stability floor: each remesh leaves a stress-recovery transient that heals "
         "over ~3 kyr (compaction-flow remesh-crossing smoke), and faster fires let the kicks compound. Keep "
         "it at or above the healing time of your setup. Must be >= 0.\n")
        ("mesh.mmg_dc_nodes", opt::value<double>(&p.mesh.mmg_dc_nodes)->default_value(0.0),
         "delta_c-legality mesh refinement: keep at least N = this many elements per local "
         "compaction length delta_c = sqrt(k(phi)*zeta_eff/eta_f) (.compaction res_dc_h_min). The "
         "metric is min-clamped to delta_c/(1.5*N), floored as in mmg_dc_min_size; R8 splits "
         "under-resolved elements, and R5 and the size trigger share the target (arm "
         "mmg_size_trigger_frac). 6 recommended; below 3, the legality floor (Connolly & "
         "Podladchikov 2007), warns; converged >= 8. Where all of the background is illegal "
         "raise mat.compaction_viscosity_ratio instead. Requires control.porosity_evolution_option = 3 and mat.porosity_min "
         "> mat.percolation_threshold. 0 (default) = off.")
        ("mesh.mmg_dc_min_size", opt::value<double>(&p.mesh.mmg_dc_min_size)->default_value(0.0),
         "Floor [m] on the delta_c target size of mmg_dc_nodes (a cost guard). The target floor "
         "is max(2*hmin, the MMG metric floor (see mmg_remesh_defensive_tiny_ratio), this "
         "value), hmin = smallest_size^(1/NDIMS)*resolution; 0 (default) adds no floor. A "
         "nonzero value below hmin is an error: MMG clips it, and the size trigger would fire "
         "forever. Must be >= 0.")
        ("mesh.mmg_dc_max_nelem", opt::value<double>(&p.mesh.mmg_dc_max_nelem)->default_value(0.0),
         "Element budget of the delta_c refinement (mmg_dc_nodes): if the dc-clamped metric "
         "predicts more elements, the dc targets are enlarged uniformly to fit and a [dc-metric] "
         "line reports the elements per delta_c reached. All consumers (metric, R5, R8, size "
         "trigger) see the relaxed targets; the relaxation restarts from 1 at every metric "
         "build. It guards against an element-count blow-up when the refinement is armed where "
         "all of the background is illegal. A soft cap (MMG delivers ~15% more). 0 (default) = "
         "3x the base metric's predicted count, anchored to the init size hint so remeshes "
         "cannot ratchet it up. DEV(tried, 2026-07-31): unbudgeted, that case grew 73x "
         "(doc/dev/compaction-flow.md, dc-budget).")

        ("mesh.remesh_deborah_min", opt::value<double>(&p.mesh.remesh_deborah_min)->default_value(1e0),
         "During remeshing the element stress is a Deborah-number-weighted blend of "
         "the NN-remapped stress and the SPR recovery, De = Maxwell time / time since "
         "the last remesh. The weight is a smoothstep -- the cubic 3t^2 - 2t^3, flat "
         "at both ends -- in log10(De): high-De (cold, effectively "
         "elastic) elements keep the NN stress, preserving elastic stress memory; "
         "low-De (weak, viscous) elements take the SPR average, which suppresses "
         "element-scale noise. This sets the De at or below which the remeshed "
         "stress is purely the SPR recovery.")

        ("mesh.remesh_deborah_max", opt::value<double>(&p.mesh.remesh_deborah_max)->default_value(1e2),
         "Finite De at or above which the remeshed stress is purely the NN-remapped stress. "
         "The default puts the two limits two decades apart, which keeps them clear of "
         "the De = 1 crossover while remesh intervals themselves vary by a factor of a "
         "few between events; widen it to blend more of the domain, narrow it to make "
         "the switch sharper. The window width is otherwise untuned.")

        // for mesh optimization with MMG2D/3D
        ("mesh.mmg_debug", opt::value<int>(&p.mesh.mmg_debug)->default_value(0),
         "Run MMG remesher in debug mode? No:0; Yes:1\n")
        ("mesh.mmg_verbose", opt::value<int>(&p.mesh.mmg_verbose)->default_value(0),
         "Verbosity level of MMG remesher. For debugging, set a value greater than 4.\n")
        ("mesh.mmg_hausd_factor", opt::value<double>(&p.mesh.mmg_hausd_factor)->default_value(0.01),
         "Factor multiplied to param.mesh.resolution to set the Hausdorff distance between original and remeshed surfaces. "
         "At 0.01 MMG refines a sharply bent free surface down to its size floor and builds elements "
         "below the tiny-element trigger there, so the trigger fires at nearly every quality check: "
         "use 0.02-0.05 along a 3D fault scarp and 0.1 on the top/wall ridges next to restored side "
         "walls. MMG3D does not bound its top-surface edge swaps between pinned nodes by this "
         "distance.\n")
        ("mesh.mmg_init_coarsening_factor", opt::value<double>(&p.mesh.mmg_init_coarsening_factor)->default_value(10.0),
         "Coarsening factor for the two-stage TetGen+MMG init mesh. TetGen creates a mesh "
         "with element volumes scaled by factor^NDIMS; MMG then refines to target resolution. "
         "Higher values = smaller coarse mesh = faster TetGen but more MMG work. At least 1. "
         "Default: 10.")
        ("mesh.use_mmg_init", opt::value<bool>(&p.mesh.use_mmg_init)->default_value(false),
         "Use two-stage TetGen+MMG initialization? "
         "Set to yes for metric-aware refinement; no (default) uses plain triangle/tetgen init "
         "(MMG still refines its restored walls under remeshing_option 13 and, on a moving mesh, "
         "its weak zone: see mmg_remesh_size_recovery_ratio). Under "
         "mattype_option 0, which reads the regional attributes as mattypes, a boundary between "
         "them stays on the .poly line in 2D and can move by up to about half a coarse element in "
         "3D (see mmg_init_coarsening_factor).")
        ("mesh.mmg_metric_refine_coeff", opt::value<double>(&p.mesh.mmg_metric_refine_coeff)->default_value(5.0),
         "Plastic-strain sensitivity of the MMG remeshing metric: the target element volume is "
         "scaled by 1/(1 + coeff*plastic_strain), so the target edge length by that ratio^(1/NDIMS) "
         "(whether a node keeps its finest target: see mmg_metric_refine_recover). 0 disables "
         "plastic refinement from "
         "a fresh start (the metric floor, the surface-motion inflation of shrinking top elements "
         "and the option-13 restored-wall cap still apply). MMG starts from this target except at a "
         "node on a required edge (an edge of a frozen element or, in 2D, an option-13 "
         "material-interface edge) that belongs to no refined element (see "
         "mmg_remesh_active_plstrain): there it starts from the mean length of the required edges "
         "through the node, MMG's own rule. Larger values mesh a plastically strained zone finer, "
         "down to the metric floor (see mmg_remesh_defensive_tiny_ratio): a shear band can localize "
         "narrower, at more elements and, where an elastic, advection or diffusion limit sets dt, a "
         "shorter time step. Default 5.")
        ("mesh.mmg_metric_refine_recover",
         opt::value<bool>(&p.mesh.mmg_metric_refine_recover)->default_value(false),
         "no (default): each node keeps the finest plastic-strain size target (see "
         "mmg_metric_refine_coeff) it has had at a remesh, so a refined zone stays refined where the "
         "target coarsens, chiefly where plastic strain drops (the remap of rebuilt elements, the 2D "
         "top-element plastic-strain decay, a growing top element); the mesh can then hold more "
         "elements. Size recovery (mmg_remesh_size_recovery_ratio) measures against the kept size, and "
         "material entering through a restored side wall starts unrefined. yes: the target follows "
         "the current plastic strain. The record is checkpointed: with no, a restart that lowers "
         "mmg_metric_refine_coeff (even to 0) keeps the sizes recorded before it, and a restart that "
         "switches from yes to no holds from the last remesh's targets.")
        ("mesh.mmg_metric_refine_phi", opt::value<bool>(&p.mesh.mmg_metric_refine_phi)->default_value(false),
         "Melt-fraction refinement of the MMG metric: an element's target volume is divided by "
         "max(1 + mmg_metric_refine_coeff*plastic_strain, 1 + mmg_metric_phi_coeff*max(phi - "
         "phi_c, 0)), phi_c = mat.percolation_threshold. R9 splits an element larger than "
         "mmg_size_trigger_ratio x its melt target in place, the free-surface band included; R5 "
         "coarsens it back when the melt leaves (not in the band). Arm mmg_size_trigger_frac for "
         "the mesh to follow moving melt. Default no.")
        ("mesh.mmg_metric_phi_coeff", opt::value<double>(&p.mesh.mmg_metric_phi_coeff)->default_value(20.0),
         "Strength of mmg_metric_refine_phi: the target element volume shrinks by 1 + "
         "coeff*max(phi - phi_c, 0). Refinement starts at phi - phi_c >= "
         "(mmg_size_trigger_ratio^NDIMS - 1)/coeff: 0.15 in 2D and 0.35 in 3D at the defaults. "
         "Unbudgeted: the melt region's element count grows by up to 1 + coeff*(porosity_max - "
         "phi_c). Default 20, a 2D heuristic.")
        ("mesh.mmg_metric_phi_sealed", opt::value<bool>(&p.mesh.mmg_metric_phi_sealed)->default_value(false),
         "With mmg_metric_refine_phi: connected melt in an element whose background melt "
         "(ic.porosity_blob_background_mat, else ic.porosity_blob_background) is below phi_c -- a "
         "channel through sealed rock -- refines at the full excess porosity_max - phi_c "
         "(unbudgeted). Damage that lowers phi_c below the background unseals a host; with no "
         "background set all are sealed. Pair it with mmg_size_trigger_frac. Default no.")
        ("mesh.mmg_remesh_phi_trigger", opt::value<bool>(&p.mesh.mmg_remesh_phi_trigger)->default_value(false),
         "Melt-change remesh trigger: fire a remesh (return code 5) when any element's melt "
         "excess max(phi - phi_c, 0) moved by more than mmg_remesh_phi_buffer since the last "
         "remesh, no sooner than mmg_size_trigger_holdoff_yr. A fresh start first refines the "
         "initial mesh to the melt (up to 3 R9 remeshes at t = 0, the initial conditions "
         "re-evaluated). Requires mmg_metric_refine_phi, control.has_moving_mesh and "
         "meshing_elem_shape = 0. Default no.")
        ("mesh.mmg_remesh_phi_buffer", opt::value<double>(&p.mesh.mmg_remesh_phi_buffer)->default_value(0.05),
         "Sensitivity of mmg_remesh_phi_trigger: a remesh fires once any element's melt excess "
         "moved by more than this. R9 refines at an excess of (mmg_size_trigger_ratio^NDIMS - "
         "1)/mmg_metric_phi_coeff (0.15 in 2D at the defaults); the default 0.05, a third of "
         "that, is a guess. A smaller value follows the melt sooner but fires more remeshes that "
         "keep the mesh. Must be > 0.")
        ("mesh.mmg_aniso_wall_ratio", opt::value<double>(&p.mesh.mmg_aniso_wall_ratio)->default_value(0.0),
         "Anisotropic MMG metric at inflow restored side walls (remeshing_option 13). 0 (default): "
         "off, isotropic. >= 1: aspect ratio; the inflow-wall elements are coarsened by this factor "
         "normal to the wall and kept fine along it, so the incoming column is carried by thin, wide "
         "elements. MMG's hmax (see largest_size) caps the aspect (~5.5 in 2D, "
         "~3.1 in 3D at the default largest_size). Other values below 1 are rejected.")

        // for virtual topology
        ("mesh.vt_size", opt::value<double>(&p.mesh.vt_size)->default_value(0.5),
         "Cell size of the virtual-topology marker grid (in unit of mesh.resolution), used by the "
         "serpentinization grid (mat.phase_change_option 3 with mat.has_serpentinization). 0.5 = half an "
         "element edge: the one-element-thick slab crust "
         "gets its own wet-crust-dominant cell row instead of averaging with the mantle above, while a "
         "cell nominally (elements of edge mesh.resolution) holds ~2.3 markers in 2D (~4.2 in 3D) at the "
         "default 4 per element; a refined mesh puts more in each cell. Heuristic, untuned. With serpentinization "
         "on it must be > 0, and mesh.resolution * mesh.vt_size must not exceed mat.serpentinization_thickness. "
         "The grid is rebuilt at each mesh.quality_check_step_interval and after each remesh.")
        ;

    cfg.add_options()
        ("markers.init_marker_option", opt::value<int>(&p.markers.init_marker_option)->default_value(1),
         "How to generate markers?\n"
         "1: randomly distributed markers.\n"
         "2: regularly spaced markers.\n")
        ("markers.markers_per_element", opt::value<int>(&p.markers.markers_per_element)->default_value(4),
         "Number of markers per element. Used when init_marker_option=1.")
        ("markers.init_marker_spacing", opt::value<double>(&p.markers.init_marker_spacing)->default_value(0.3),
         "Spacing of markers (in unit of mesh.resolution). Used when init_marker_option=2. An "
         "element the grid misses gets min_num_markers_in_element (at least 1) markers of its "
         "initial material, with a warning.")
        ("markers.min_num_markers_in_element", opt::value<int>(&p.markers.min_num_markers_in_element)->default_value(3),
         "When the number of markers in an element is less than this number, a new marker will be replenished in the element.")
        ("markers.replenishment_option", opt::value<int>(&p.markers.replenishment_option)->default_value(2),
         "How to determine the mattype of replenished markers?\n"
         "0: always set to 0 (fastest option).\n"
         "1: by the probability of marker mattype of the element or surrounding elements.\n"
         "2: same as the mattype of the nearest marker (slowest option).\n"
         "12: if the element's surviving markers are all one mattype, use that mattype directly "
         "(deposit-time interpolated for mattype_sediment, as in option 2); otherwise fall back "
         "to option 2 (nearest marker). Exact in single-material elements.\n"
         "At a remesh, independently of this option, an element whose part inside the old mesh lies "
         "in one old element whose markers were all one mattype gets that mattype, and with "
         "remeshing_option 13 an element at a receiving wall gets the wall's recorded layering (see "
         "remeshing_option).")
        ("markers.random_seed", opt::value<uint>(&p.markers.random_seed)->default_value(1),
         "Random seed of marker position. If 0, the current time is used as the seed.")
        ;

    cfg.add_options()
        ("control.gravity", opt::value<double>(&p.control.gravity)->default_value(10),
         "Magnitude of the gravity (in m/s^2)")

        ("control.characteristic_speed",
         opt::value<double>(&p.control.characteristic_speed)->default_value(0),
         "Characteristic tectonic speed (in m/s). "
         "It is used to estimate the size of stable time step. "
         "If it is 0, its value is inferred from the imposed boundary velocity. "
         "Set it to other value if the imposed boundary velocity is 0 everywhere.")

        ("control.is_quasi_static", opt::value<bool>(&p.control.is_quasi_static)->default_value(true),
         "Is the simulation quasi-static or dynamic? If quasi-static, inertial scaling and strong damping is applied.\n")
        ("control.dt_fraction", opt::value<double>(&p.control.dt_fraction)->default_value(1.0),
         "Take dt as a fraction of max. stable time step size (0-1).\n")
        ("control.fixed_dt", opt::value<double>(&p.control.fixed_dt)->default_value(0),
         "Fixed dt size (in seconds). If 0, dt sized will be determined dynamically.\n")
        ("control.inertial_scaling", opt::value<double>(&p.control.inertial_scaling)->default_value(1e5),
         "Scaling factor for inertial (a large number)")
        ("control.strain_inert", opt::value<double>(&p.control.strain_inert)->default_value(0),
         "Strain tolerance per step of the strain-based inertial scaling. When > 0, overrides inertial_scaling:\n"
         "  dt_elastic = 0.5 * minl * strain_inert / vbc  (vbc floored by vbc_fallback when zero).\n"
         "  pseudo_speed = vbc / strain_inert.\n")
        ("control.xReyn", opt::value<double>(&p.control.xReyn)->default_value(0),
         "Reynolds limiter. When > 0, caps rho_inert so Re <= xReyn:\n"
         "  rho_inert2 = xReyn * visc_min / (vel_max * zlength); use min(rho_inert, rho_inert2).\n")
        ("control.vbc_fallback", opt::value<double>(&p.control.vbc_fallback)->default_value(1e-12),
         "Floor on the max velocity-BC magnitude in m/s (default 1e-12 = ~0.03 mm/yr).\n"
         "Keeps the pseudo-inertial mass bounded when all velocity BCs are zero\n"
         "(buoyancy-driven runs); must be > 0.\n")
        ("control.strain_inert_vbc_fallback", opt::value<double>(&p.control.strain_inert_vbc_fallback)->default_value(0),
         "Floor [m/s] on the velocity that sets the strain_inert pseudo speed;\n"
         "0 = off. It keeps rho_inert = pwave/pseudo_speed^2 bounded when the true\n"
         "velocity is tiny, so convection can start. Only with strain_inert > 0; must exceed\n"
         "control.vbc_fallback. dt_elastic uses the same floored velocity; dt_advection and the\n"
         "xReyn cap keep the true one.\n")
        ("control.compaction_checkerboard_warn", opt::value<double>(&p.control.compaction_checkerboard_warn)->default_value(0.01),
         "Compaction flow: warn once when the element-scale pressure checkerboard (.compaction\n"
         "res_cb_rms: over the elements at the viscosity floor, the rms of P_s/P_ref minus its\n"
         "face neighbours' mean) exceeds this; past it the element-scale pressures are not\n"
         "physical. A defaulted value is off; set it to arm the warning. 0 = off.\n")
        ("control.compaction_checkerboard_stop", opt::value<double>(&p.control.compaction_checkerboard_stop)->default_value(0.0),
         "Compaction flow: end the run cleanly at the first output whose res_cb_rms exceeds this\n"
         "(the frame is the last; the manifest says stopped_by = compaction_checkerboard_stop; exit 0).\n"
         "0 = off.\n")
        ("control.dt_collapse_factor", opt::value<double>(&p.control.dt_collapse_factor)->default_value(1e25),
         "Quasi-static strain_inert runs: stop with an error, writing the state, when dt_elastic\n"
         "falls this many times below the smallest dt_elastic of the previous output interval: a\n"
         "force that motion does not relax runs the pseudo-mass (~1/vmax^2) away into NaN. A\n"
         "local slip that stops by itself also dips dt, because the mass follows the GLOBAL vmax:\n"
         "3.7e5x (test-cf-rockfreeze-pair-tiny) and ~1e20x (a softening shear zone that slips\n"
         "~65 m), both recovering. The default sits above them. Use output_time_interval_in_yr;\n"
         "with output_step_interval it may never trip. 0 = off; the first interval after a start\n"
         "or restart is not checked.\n"
         "DEV(provisional, 2026-12-01): 1e25 rests on one run set (doc/dev/compaction-flow.md, dt-collapse-guard).\n")

        ("control.damping_option", opt::value<int>(&p.control.damping_option)->default_value(1),
         "How to damp the elastic wave?\n"
         "0: no damping.\n"
         "1: damping/acceleration depends on force and direction of velocity.\n"
         "2: damping depends on force.\n"
         "3: damping/(weaker) acceleration depends on force and direction of velocity.\n"
         "4: Rayleigh damping.\n")
        ("control.damping_factor", opt::value<double>(&p.control.damping_factor)->default_value(0.8),
         "A factor for force damping (0-1)")
        ("control.has_highpass_damping", opt::value<bool>(&p.control.has_highpass_damping)->default_value(false),
         "Damp the fluctuating part of the velocity? Adds the nodal force\n"
         "-alpha * mass * (vel - vbar), where vbar is a running mean of the velocity over an\n"
         "averaging time T_f. Motion steadier than T_f (creep, steady fault slip, rigid rotation) is not\n"
         "damped; faster fluctuations, the elastic P and S waves of the mass-scaled solver, are,\n"
         "with damping ratio alpha/(2*omega). It removes the strain-rate noise radiated by\n"
         "slipping faults, at no cost in dt. Acts on top of control.damping_option. It adds no\n"
         "length scale, so it does not make shear bands mesh-independent. Needs\n"
         "control.is_quasi_static and not control.has_PT, and is not available with\n"
         "control.use_global_velocity_scaling (which RSF rheologies turn on: the pseudo wave speed\n"
         "then changes over an earthquake cycle, and one alpha and T_f cannot follow it) or in MPI\n"
         "or GPU builds. The mean velocity is interpolated through remeshing like vel and is\n"
         "checkpointed.\n")
        ("control.highpass_damping_rate", opt::value<double>(&p.control.highpass_damping_rate)->default_value(0),
         "Damping rate alpha of control.has_highpass_damping (in 1/s). 0: 50 * c / L, where\n"
         "c = max boundary velocity (or control.characteristic_speed) * control.inertial_scaling\n"
         "is the pseudo wave speed and L the largest extent of the initial domain; this damps\n"
         "the domain-scale modes about 6.5 times critically. For motion slower than T_f the\n"
         "force acts as an added mass alpha * T_f * mass, which slows that motion (the drift\n"
         "toward equilibrium, not the pseudo waves) by sqrt(1 + alpha * T_f), which the startup\n"
         "line prints (with the default alpha and T_f = 10 H / c, sqrt(1 + 500 H / L): ~22 on a\n"
         "square domain, ~7 on a 10:1 one). Keep it much smaller than c / V\n"
         "(= control.inertial_scaling for V the max boundary velocity). Gravity-driven adjustment\n"
         "slows by the same factor: a model that starts out of isostatic balance relaxes that\n"
         "many times slower. Relax it first with ic.isostasy_adjustment_time_in_yr, which runs\n"
         "before the damping starts, or use a shorter T_f.\n")
        ("control.highpass_averaging_time", opt::value<double>(&p.control.highpass_averaging_time)->default_value(0),
         "Averaging time T_f of the running mean of control.has_highpass_damping (in seconds); not\n"
         "the time the damping takes to act, which is 1/alpha. Required, > 0, when the damping is\n"
         "on: the running mean treats motion that changes faster than T_f as noise, so a T_f\n"
         "near the time over which a fault localizes damps the localization itself. Set it longer\n"
         "than the wave periods and shorter than the time over which the slip rates should\n"
         "change. A start is 10 * H / c, ten wave crossings of the smallest extent H of the\n"
         "initial domain, which the startup line prints; check the localization against a run\n"
         "without damping.\n")
        ("control.compaction_solid_vel_state", opt::value<bool>(&p.control.compaction_solid_vel_state)->default_value(true),
         "Compaction flow only: integrate the momentum in the solid velocity vel_s and derive the "
         "mixture velocity vel = vel_s + phi_n*v_d. no "
         "integrates the mixture and derives vel_s by subtraction, which feeds the pair-mode "
         "velocity instability. The damping sign test follows the integrated state. Default yes. "
         "Migration (DEV, 2026-08-19): the default was no.")
        ("control.compaction_damp_solid_vel", opt::value<bool>(&p.control.compaction_damp_solid_vel)->default_value(false),
         "Compaction flow + damping_option 1: test the damping sign against vel_s. "
         "compaction_solid_vel_state = yes already does; with compaction_solid_vel_state = no the tested field "
         "is not the integrated state, and the damper destabilizes the run. Default no. "
         "DEV(tried, 2026-08-19): alone it grew the instability 2.4x faster (doc/dev/compaction-flow.md, "
         "damp-solid-vel).")

        ("control.nmd_stab_modulus", opt::value<double>(&p.control.nmd_stab_modulus)->default_value(0.01),
         "Elastic penalty on the NMD sub-patch volumetric null space "
         "(doc/dev/nmd-subpatch-stabilization.md): adds sigma = K_hg * vol_drift to the "
         "element normal stress in update_force only (not stored, so the yield mapping and the "
         "compaction-flow pair do not see it), against the stress-free drift of div v - edvoldt where "
         "strength ~ 0. < 1: a ratio, K_hg = value * bulkm(e) (recommended 0.01); >= 1: an "
         "absolute modulus [Pa]; 0 = off. Default 0.01. Migration (DEV, 2026-08-21): the "
         "default was 0; set 0 to reproduce earlier runs.")
        ("control.nmd_stab_deadband", opt::value<double>(&p.control.nmd_stab_deadband)->default_value(0.01),
         "Dead band for the nmd_stab_modulus penalty: |vol_drift| below this carries no "
         "penalty, so resolved volumetric transients (compaction waves ~1e-2 strain) "
         "never feel it; only secular drift beyond it is priced.")
        ("control.remesh_projection_tol", opt::value<double>(&p.control.remesh_projection_tol)->default_value(1e-4),
         "Relative residual reduction the post-remesh stress projection (compaction flow only) stops "
         "at: 1e-4 leaves the remap's "
         "force shock four decades below its size, under the damper's per-step change.")
        ("control.remesh_projection_max_iter", opt::value<int>(&p.control.remesh_projection_max_iter)->default_value(5000),
         "Iteration cap of the projection solve, ~15-35x the 150-360 Jacobi-PCG iterations of "
         "2-D meshes of 830-5400 DOF; a miss is warned and the partial correction applied.")
        ("control.ref_pressure_option", opt::value<int>(&p.control.ref_pressure_option)->default_value(0),
         "How to define reference pressure?\n"
         "0: using density of the mat.mattype_ref-th material to compute lithostatic pressure.\n"
         "1: computing reference pressure from the PREM model.\n"
         "2: computing reference pressure from the PREM model, modified for continent.\n"
         "3: depth-integrated lithostatic pressure using linear thermal gradient between\n"
         "   surface_temperature and mantle_temperature.\n"
         "4: two-layer hydrostatic profile for the RTI benchmark (rho0[0] over rho0[1],\n"
         "   interface at mesh.zlength/2).\n"
         "Options 1 and 2 need mesh.zlength, and the depth of the mesh, <= 2891 km, the depth of the last row of the PREM table.\n"
         "Any other value is rejected at startup.\n"
         "The initial stress, the derived \"reference pressure\" and the stress remap at remeshing\n"
         "read it at the depth below the current surface z_surf(x), with the load of the relief\n"
         "attenuated with the depth d below the local surface by the elastic half-space mean-stress\n"
         "kernel, h_eff = sum_k h_k exp(-k d). With bc.has_water_loading, they also add the weight\n"
         "of the water above a surface below control.surf_base_level, attenuated by the same kernel,\n"
         "so the initial stress at the seafloor matches the water load, and a remesh moves the stress\n"
         "relative to the same rule on the current surface. A flat, dry initial surface at z = 0\n"
         "starts from the lithostat below z = 0. Under relief the start is still out of balance:\n"
         "an isotropic stress cannot balance the horizontal gradient of the reference, so the\n"
         "first steps carry that transient.\n"
         "The support of a side wall with a free normal is this reference below the initial\n"
         "surface, fixed for the run, so the wall starts on the stress next to it. The Winkler\n"
         "compensation_pressure carries a reference column whose rock surface lies at z = 0; with\n"
         "water loading, also the water above z = 0 when the sea level lies above it. So the base\n"
         "sinks from the first step under a mean rock elevation above z = 0, or under more water\n"
         "than that column carries.\n")
        ("control.is_using_mixed_stress", opt::value<bool>(&p.control.is_using_mixed_stress)->default_value(true),
         "If use Nodal Mixed Discretization For Stress. Under control.compaction_yp_pair the mixing only spreads the "
         "plastic trace returns, which pump compression into voided lid elements and, from a dry "
         "tension-cutoff hinge, into the dry roof beside it: control.compaction_cavitation_nmd_exclude (on by default "
         "in a cavitating pair) stops that; turning the mixing off instead changes every yielding element "
         "(doc/dev/compaction-flow-cavitation.md).")
        ("control.iterative_return_mapping_option",
         opt::value<int>(&p.control.iterative_return_mapping_option)->default_value(0),
         "Strength used by the Mohr-Coulomb return mapping when the friction or\n"
         "dilation angle weakens with plastic strain.\n"
         "0: friction and dilation at the start of the step; cohesion follows the\n"
         "   plastic strain of the step (default).\n"
         "1: (experimental) iterate until cohesion, friction and dilation all match the\n"
         "   plastic strain at the end of the step (backward Euler). Slower where\n"
         "   friction or dilation weakens; less dependent on the step size. Where more\n"
         "   than one plastic increment matches, it can take a later one than the\n"
         "   smallest, with more plastic strain in the step.\n"
         "Both give the same result when only cohesion weakens.\n")

        ("control.surface_process_option", opt::value<int>(&p.control.surface_process_option)->default_value(0),
         "What kind of surface processes? 0: no surface processes. "
         "1: using simple diffusion to modify surface topography. "
         "11: using GoSPL landscape evolution model. "
         "101: custom function. "
         "102: diffusion plus terrigenous and, when their rates are positive, hemipelagic and pelagic "
         "deposition (2D only).")
        ("control.surface_diffusivity", opt::value<double>(&p.control.surface_diffusivity)->default_value(1e-6),
         "Finite nonnegative diffusivity of surface topography (m^2/s).")
        ("control.surf_diff_ratio_terrig", opt::value<double>(&p.control.surf_diff_ratio_terrig)->default_value(1.),
         "Finite nonnegative ratio of terrigenous to standard diffusivity in 2D.")
        ("control.surf_diff_ratio_marine", opt::value<double>(&p.control.surf_diff_ratio_marine)->default_value(1.),
         "Finite nonnegative ratio of marine to standard diffusivity in 2D.")
        ("control.surf_base_level",opt::value<double>(&p.control.surf_base_level)->default_value(0.e0),
         "Base level of surface processes (m); also the sea level used by bc.has_water_loading.")
        ("control.surface_process_gospl_config_file", opt::value<std::string>(&p.control.surface_process_gospl_config_file)->default_value(""),
         "Configuration file path for GoSPL surface processes (used with surface_process_option = 11).")
        ("control.gospl_coupling_frequency", opt::value<int>(&p.control.gospl_coupling_frequency)->default_value(1),
         "Run GoSPL coupling every N DES steps (used when gospl_coupling_mode = steps).")
        ("control.gospl_coupling_interval_in_yr", opt::value<double>(&p.control.gospl_coupling_interval_in_yr)->default_value(1000.0),
         "Run GoSPL coupling every T years (used when gospl_coupling_mode = time). E.g. 1000 = couple once per 1000 yr.")
        ("control.gospl_coupling_mode", opt::value<std::string>(&p.control.gospl_coupling_mode)->default_value("steps"),
         "Coupling frequency mode: 'steps' (use gospl_coupling_frequency) or 'time' (use gospl_coupling_interval_in_yr).")
        ("control.gospl_velocity_coupling", opt::value<bool>(&p.control.gospl_velocity_coupling)->default_value(true),
         "Send all three DES surface velocity components (vx, vy, vz) to GoSPL each coupling step. "
         "vz drives uplift/subsidence; vx/vy drive semi-Lagrangian horizontal advection of GoSPL topography.")
        ("control.gospl_mesh_resolution", opt::value<double>(&p.control.gospl_mesh_resolution)->default_value(-1.0),
         "GoSPL mesh node spacing in meters (default: -1 = auto-size based on DES surface nodes). Set to desired resolution for control over GoSPL grid density.")
        ("control.gospl_mesh_perturbation", opt::value<double>(&p.control.gospl_mesh_perturbation)->default_value(0.3),
         "Fraction of grid spacing to randomly perturb node positions (0-1). 0 = regular grid, 0.3 = moderate perturbation to avoid grid artifacts.")
        ("control.gospl_mesh_padding", opt::value<double>(&p.control.gospl_mesh_padding)->default_value(0.1),
         "Fractional extension of the GoSPL mesh beyond the DES domain on each side (default: 0.1 = 10%). Keeps DES nodes in the interior of GoSPL's mesh, away from boundary artifacts.")
        ("control.terrig_sediment_diffusivity",opt::value<double>(&p.control.terrig_sediment_diffusivity)->default_value(3.17e-6),
         "Submarine diffusion coefficient (=100 m^2/yr, Kaufman et al., 1991) (in m^2/s).")
        ("control.terrig_depth_coefficient",opt::value<double>(&p.control.terrig_depth_coefficient)->default_value(5e-4),
         "Submarine diffusion coefficient decay (Kaufman et al., 1991) (in m^-1).")
        ("control.is_reporting_terrigenous_info",opt::value<bool>(&p.control.is_reporting_terrigenous_info)->default_value(false),
         "If report surface terrigenous information.")
        ("control.hemipelagic_sedimentation_rate",opt::value<double>(&p.control.hemipelagic_sedimentation_rate)->default_value(3.17e-11),
         "Hemipelagic sedimentation (Emmerich et al., 2009) (1 km/Myr ~= 3.17e-11 m/s)")
        ("control.hemipelagic_width",opt::value<double>(&p.control.hemipelagic_width)->default_value(90.),
         "Width of the productivity function (m)")
        ("control.hemipelagic_max_depth",opt::value<double>(&p.control.hemipelagic_max_depth)->default_value(40.),
         "Maximum accumulation bathymetry (m)")
        ("control.pelagic_sedimentation_rate",opt::value<double>(&p.control.pelagic_sedimentation_rate)->default_value(1.585e-12),
         "Pelagic sedimentation rate (Emmerich et al., 2009) (0.05 km/Myr ~= 1.585e-12 m/s)")
        ("control.pelagic_increasing_width",opt::value<double>(&p.control.pelagic_increasing_width)->default_value(30.),
         "Width of the suface increasing zone (m)")

        ("control.terrig_sediment_volume",opt::value<double>(&p.control.terrig_sediment_volume)->default_value(1.),
         "The volume of the sediment bring from continent source (in m^3/s). "
         "5e7 ton/yr ~= 1 m^3/s")
        ("control.terrig_sediment_area",opt::value<double>(&p.control.terrig_sediment_area)->default_value(3.17e-7),
         "The are of the sediment bring from continent source (=10 m^2/yr) (in m^2/s). "
         "Assuming the width of the channel is 50 km, 5e7 ton/yr ~= 2.e-5 m^2/s")

        ("control.has_thermal_pressurization", opt::value<bool>(&p.control.has_thermal_pressurization)->default_value(false),
         "Apply drained thermal expansion stress to the solid skeleton and thermal expansion to fluid content. "
         "Requires hydraulic and thermal diffusion and an elastic bulk response.")
        ("control.has_shear_heating", opt::value<bool>(&p.control.has_shear_heating)->default_value(false),
         "Convert accepted viscous, plastic and frictional work to heat, including with conduction off. "
         "Pending energy is deposited at the next "
         "physical thermal update, independently of changes in timestep; initial PT equilibration "
         "does not generate heat. Nonnegative dissipation is converted with unit heat fraction.")
        ("control.has_darcy_heat_advection", opt::value<bool>(&p.control.has_darcy_heat_advection)->default_value(false),
         "Transport heat with Darcy flow. Requires saturated hydraulics. The low-order spatial scheme "
         "adds numerical diffusion which increases with the cell Peclet number.")
        ("control.has_darcy_thermal_buoyancy", opt::value<bool>(&p.control.has_darcy_thermal_buoyancy)->default_value(false),
         "Use Boussinesq fluid density relative to bc.surface_temperature in Darcy gravity "
         "and hydrostatic initialization. Requires hydraulics.")
        ("control.has_poroelastic_pressure_feedback", opt::value<bool>(&p.control.has_poroelastic_pressure_feedback)->default_value(true),
         "Include mechanical changes in the hydraulic source. With false, use the constant mean total stress capacity "
         "1/M + alpha^2/K, with K + G/3 for the in-plane mean in 2D.")
        ("control.has_thermal_diffusion", opt::value<bool>(&p.control.has_thermal_diffusion)->default_value(true),
         "Solve heat conduction. A moving mesh still advects temperature with conduction off. "
         "Darcy heat advection is controlled by control.has_darcy_heat_advection. "
         "Radiogenic heat is active with conduction or Darcy heat advection. Saturated hydraulic models "
         "use rock/water heat capacity and weight radiogenic heat by the solid volume fraction.")
        ("control.has_hydraulic_diffusion", opt::value<bool>(&p.control.has_hydraulic_diffusion)->default_value(false),
         "Does the model have hydraulic diffusion? If not, pore pressure is advected, but not diffused. "
         "The third entry (index 2) of 'fluid balance' is net extraction by wells and point sources. "
         "Positive values count fluid removed.\n")
        ("control.fluid_mass_option", opt::value<int>(&p.control.fluid_mass_option)->default_value(0),
         "Fluid content: 0 linear Biot or fixed-porosity Richards, 1 finite-density water mass with evolving Biot porosity. "
         "With retention, model 1 evolves the water-filled pore fraction and requires isothermal flow.")

        ("control.porosity_evolution_option", opt::value<int>(&p.control.porosity_evolution_option)->default_value(0),
         "Porosity: 0 fixed, 1 Eulerian Biot, 2 plastic strain for permeability, 3 compaction flow. "
         "Both evolving models retain elastic water storage. Initially zero porosity requires "
         "finite-density flow. Mixed materials with initially intact solids "
         "on a moving mesh use conservative material remapping. "
         "Repeated remeshing can broaden a wet/dry front even without Darcy flow. "
         "Linear Biot storage (control.fluid_mass_option=0) evaluates 1/M at the initial porosity. "
         "With a retention law this requires control.fluid_mass_option=1. "
         "Remeshing transfers pore volume by overlap. Linear storage conserves fluid content "
         "on each connected remeshing patch.")
        ("control.hydraulic_dt_multiplier", opt::value<int>(&p.control.hydraulic_dt_multiplier)->default_value(1),
         "Integer multiplier of the hydraulic diffusion limit for the automatic mechanics timestep, at least 1. "
         "Values above 1 require control.fixed_dt=0 and hydraulic diffusion. "
         "The pressure solver uses its assembled diffusion limit to choose its substep count. "
         "With control.has_PT=true, the explicit hydraulic wave limit does not apply. "
         "Check coupling accuracy during rapid transients by reducing the multiplier or timestep.")




        ("control.has_PT", opt::value<bool>(&p.control.has_PT)->default_value(false),
         "Does the model have Pseudo-transient (PT) loop?\n")
        ("control.PT_use_running_scale", opt::value<bool>(&p.control.PT_use_running_scale)->default_value(false),
         "Use running physical initial-residual scale with a roundoff floor (epsilon=1e-6, C=1000)")
        ("control.PT_max_iter", opt::value<int>(&p.control.PT_max_iter)->default_value(5000),
         "Maximum iteration for PT loop")
        ("control.PT_relative_tolerance",opt::value<double>(&p.control.PT_relative_tolerance)->default_value(1e-6),
         "Relative tolerance on projected physical-force RMS, scaled by the first warm trial. "
         "The threshold is never below 1000 * machine epsilon * the absolute force RMS.")
        ("control.PT_absolute_tolerance", opt::value<double>(&p.control.PT_absolute_tolerance)->default_value(0.0),
         "Absolute projected-force RMS tolerance (N/m in 2D, N in 3D)")
        ("control.PT_option", opt::value<int>(&p.control.PT_option)->default_value(0),
         "PT iteration scheme. Both accept the same physical residual.\n"
         "0: accelerated pseudo-transient relaxation (Rass et al. 2022), uses PT_CFL and PT_Re.\n"
         "1: adaptive dynamic relaxation: Gershgorin fictitious mass and damping from a\n"
         "   Rayleigh-quotient estimate of the lowest mode (Underwood 1983; Papadrakakis 1981).\n")
        ("control.PT_CFL", opt::value<double>(&p.control.PT_CFL)->default_value(0.25),
         "Pseudo-wave CFL factor for local dual-time relaxation (0 < CFL <= 0.5)")
        ("control.PT_Re", opt::value<double>(&p.control.PT_Re)->default_value(14.90188239869415),
         "Positive pseudo Reynolds number for dual-time relaxation")
        ("control.PT_stagnation_window", opt::value<int>(&p.control.PT_stagnation_window)->default_value(500),
         "Warn once per solve after this many iterations without best-residual improvement; 0 disables warning")

         ("control.has_moving_mesh", opt::value<bool>(&p.control.has_moving_mesh)->default_value(true),
         "Does the model update mesh coordinates (Lagrangian)?\n")
         ("control.use_global_velocity_scaling",
          opt::value<bool>(&p.control.use_global_velocity_scaling)->default_value(false),
          "Use the global maximum model velocity to scale both dt and pseudo-density/mass scaling.\n")
        ("control.mass_scaling_reference_speed",
         opt::value<std::string>()->default_value("shear"),
         "Elastic-speed ceiling used by global velocity scaling. It sets the floor of\n"
         "the fictitious density rho_fict = K / v_elastic^2.\n"
         "shear: sqrt(G/rho), giving rho_fict >= rho K/G (default).\n"
         "bulk : sqrt(K/rho), giving rho_fict >= rho and restoring physical density\n"
         "       when the pseudo-wave speed reaches the bulk-wave ceiling.\n")
        ("control.rsf_slip_rate_projection_option",
         opt::value<int>(&p.control.rsf_slip_rate_projection_option)
             ->default_value(rsf_slip_rate_projection_maximum_shear),
         "Velocity-dimensional rate supplied to the RSF update.\n"
         "0: project the element velocity onto the maximum-shear direction inferred from stress\n"
         "   (default).\n"
         "1: use V = 2 w eps_II from the total deviatoric strain rate, where w is the\n"
         "   element's minimum altitude.\n")
        ("control.rsf_dtheta_max",
         opt::value<double>(&p.control.rsf_dtheta_max)->default_value(0.0),
         "For adaptive stepping with the aging law and total-strain rate option 1, apply\n"
         "dt <= f D_c / V and dt <= f theta over all elements. The two bounds limit\n"
         "slip within one characteristic distance and fractional healing per step.\n"
         "f must be in [0, 2); 0 (default) disables this state-update limit.\n")
        ("control.compaction_cavitation_finite_strain", opt::value<bool>(&p.control.compaction_cavitation_finite_strain)->default_value(true),
         "Finite-strain cavitation void (doc/dev/compaction-flow-cavitation.md): an open void gains "
         "(1 - vap)*dvol/(1 + dvol) per substep instead of dvol, so phi + vap stays below "
         "1 (a violation stops the run). Requires mat.cavitation and control.compaction_yp_pair. "
         "Default: on where both are on, off elsewhere.\n")
        ("control.compaction_cavitation_nmd_exclude", opt::value<bool>(&p.control.compaction_cavitation_nmd_exclude)->default_value(true),
         "Voided and dry tension-cutoff elements leave the NMD stress averaging "
         "(doc/dev/compaction-flow-cavitation.md): an element with an open void, or a dry one (melt fraction "
         "below mat.porosity_min) whose plastic return ended on the tension cutoff (deformation type 3), "
         "neither lends nor receives the patch-averaged pressure increment. Tension-cutoff returns then do "
         "not pump compression into a void, nor from a dry hinge into the dry roof beside it, which cannot "
         "relax it by compaction. Wet tension-cutoff elements still take part. Only freezing "
         "(fluid_source.melting_law) takes phi below mat.porosity_min; without it the dry rule never fires. "
         "Requires mat.cavitation, control.compaction_yp_pair and control.is_using_mixed_stress. "
         "Default: on where all three are on.\n")
        ("control.compaction_facet_gate", opt::value<bool>(&p.control.compaction_facet_gate)->default_value(true),
         "One-way percolation gate on the facet fluxes of the nodal Darcy scheme "
         "(doc/dev/compaction-flow-transport.md): no facet carries melt out of an "
         "element at or below max(porosity_min, phi_ce), an exporter sends at most its melt above "
         "porosity_min per substep, and nothing enters an element at porosity_max (whose clamp is "
         "not conservative, .compaction led_clamped). The pf smoother still leaks pressure into gated "
         "cells. Default yes where it applies (compaction flow, percolation_threshold > 0, "
         "porosity_min below it; mesh.mmg_dc_nodes needs the reverse), off elsewhere, where an "
         "explicit yes is an error. no = the routed clip (soft).\n")
        ("control.compaction_weakened_viscosity_floor", opt::value<double>(&p.control.compaction_weakened_viscosity_floor)->default_value(1e17),
         "Compaction-flow melt-weakened matrix shear-viscosity floor [Pa s], for solver stability "
         "(tau_Maxwell >> dt; keep >> mat.fluid_visc). It also sets zeta and delta_c where it "
         "binds (phi >= ln(eta_s/floor)/porosity_weakening), so sweep it when channel geometry "
         "matters. Default 1e17.\n")
        ("control.compaction_pc_limit_ratio", opt::value<double>(&p.control.compaction_pc_limit_ratio)->default_value(1.0),
         "Compaction-flow compaction-pressure limit: |P_c| is capped at compaction_pc_limit_ratio*max(|P_s|,compaction_pc_limit_floor). "
         "Bounds the stiff zeta*edvoldt amplification of localized strain rate (e.g. plastic strain-softening) "
         "that otherwise drives a runaway pore-pressure spike. Default 1.\n")
        ("control.compaction_pc_limit_floor", opt::value<double>(&p.control.compaction_pc_limit_floor)->default_value(0.0),
         "Compaction-flow floor [Pa] on |P_s| in the P_c clamp, |P_c| <= compaction_pc_limit_ratio*max(|P_s|, "
         "compaction_pc_limit_floor), so the viscous compaction resistance survives at the free surface (P_s "
         "-> 0), where the volumetric checkerboard grows. Set ~zeta*div(v_s). Default 0 (off).\n")
        ("control.compaction_yp_pair", opt::value<bool>(&p.control.compaction_yp_pair)->default_value(false),
         "Yarushina-Podladchikov visco-elastic effective-pressure pair (Y&P 2015): the "
         "volumetric law becomes dP_t = -K*dvol + dP_f - (K*dt/((1-phi)*zeta))*P_e and dP_f = "
         "-dt*divq/S_f + (dt/(S_f*(1-phi)*zeta))*P_e, per element by backward Euler in each compaction flow "
         "(sub)step sweep: mean-stress fossils decay on tau_b = (1-phi)*zeta/K and the matrix "
         "compacts toward P_e -> 0. In the free-surface band (var.is_top_elem) the pf pin is the "
         "fluid row's Dirichlet constraint and the solid row relaxes toward P_y0 = max(0, "
         "(1-phi)(ref_pressure_e - pf_pin)), which is 0 for fluid_rho0 > rho0, so the band creeps. "
         "With has_bulk_yield keep Lambda_Y >= 1 or pore_collapse_yield "
         "= 0. Requires rheology_type = maxwell or elasto-visco-plastic, compaction_pt_sweeps >= 2 (a "
         "defaulted value becomes 3), an explicit porosity_min and porosity_max < min(1, "
         "mat.biot_coeff); excludes compaction_fixed_stress and compaction_undrained. Default false.\n")
        ("control.compaction_pressure_jump_rate", opt::value<double>(&p.control.compaction_pressure_jump_rate)->default_value(0.0),
         "Pressure-jump stabilization of the pair's mixture pressure, rate form (M; 0 = off). It "
         "damps the element-scale modes of the element-constant mixture pressure where the matrix "
         "is sealed (k = 0) or delta_c is below the element size, which grow into the wet-base "
         "checkerboard (.compaction res_cb_rms) and voids: the fluid row exchanges volume across every "
         "interior facet outside the pinned band in proportion to the jump of the substep "
         "increment pf - pf0, with the shared transmissibility W_f = M |E_f| h_f^2 tau*_f / d_f "
         "(|E_f| facet length (2D) or area (3D), h_f^2 the mean V^(2/NDIMS), tau*_f the harmonic "
         "mean of tau* = 9/(32(lambda + 4G)), d_f the centroid distance). This is the P0/TPFA "
         "increment-jump stabilization (Camargo et al. 2021; their tau* is hexahedral, x3 on "
         "tets, so one M differs between 2-D and 3-D). It vanishes in a steady state and drains "
         "nothing. Needs the Anderson pf solver with compaction_aa_maxit high enough that .compaction "
         "sol_aa_fallback_fcount stays 0 after the first frame (a run that starts with the term "
         "on falls back once there). Requires compaction_yp_pair, compaction_pair_fs_form = no, "
         "compaction_pressure_solver = anderson and compaction_aa_maxit >= 2.\n")
        ("control.compaction_dphi_frac", opt::value<double>(&p.control.compaction_dphi_frac)->default_value(0.0),
         "Porosity-rate adaptive dt (YPW-code rule): cap the per-(sub)step porosity change at "
         "frac*phi0 by folding dt <= frac*phi0/|div q| into dt_compaction. Required by "
         "decompaction_weakening (0.05 recommended). 0 (default) = off.\n")
        ("control.compaction_pt_sweeps", opt::value<int>(&p.control.compaction_pt_sweeps)->default_value(1),
         "Fixed-point (pseudo-transient) sweeps of the coupled {Darcy flux -> compaction -> div "
         "q -> pf} sequence per compaction flow (sub)step, iterated from the substep-start pf/P_c to close "
         "the operator-split lag. compaction_yp_pair needs >= 2. 1 (default) = a single pass.\n")
        ("control.compaction_pt_sweeps_max", opt::value<int>(&p.control.compaction_pt_sweeps_max)->default_value(0),
         "Adaptive PT sweeps: after compaction_pt_sweeps sweeps, keep sweeping while the fixed-point "
         "residual (max of pf and P_s) is >= compaction_pt_tol/4, up to this count, so a stiff split (a "
         "pond at porosity_max) converges at no cost elsewhere. Must be 0 (the fixed count, "
         "default) or >= compaction_pt_sweeps, with compaction_pt_sweeps >= 2 and compaction_pt_tol > 0.\n")
        ("control.compaction_pt_relax", opt::value<double>(&p.control.compaction_pt_relax)->default_value(1.0),
         "Damping factor omega in (0, 1] of the PT-sweep iterate, pf^k = (1-omega)*pf^(k-1) + "
         "omega*F(pf^(k-1)). Default 1 (undamped: the iteration is monotone, so damping only "
         "slows it). Set < 1 only for a configuration whose sweep does not contract. Migration "
         "(DEV, 2026-07-28): the default was 0.7.\n")
        ("control.compaction_pt_tol", opt::value<double>(&p.control.compaction_pt_tol)->default_value(0.05),
         "PT-sweep residual tolerance. The .compaction sol_pt_resid_pf_fmax column is the last-sweep "
         "residual ||pf^k - pf^(k-1)||/||pf^k - pf^0|| (max over a frame; -1 = no multi-sweep "
         "data); above this, one stderr line per frame. It never changes dt, but sets the stops "
         "of compaction_pt_sweeps_max and the Anderson solver and the compaction_cfl_factor guard; 0 disables "
         "the warning and the guard. Default 0.05 (heuristic).\n")
        ("control.compaction_eigenstrain_max", opt::value<double>(&p.control.compaction_eigenstrain_max)->default_value(1.0e-3),
         "Compaction-flow clamp on the per-step melt-migration eigenstrain |dv_fluid| = |div(q)*dt| applied to "
         "the solid strain increment in update_stress. Bounds boundary div(q) spikes so they cannot inject "
         "a runaway volumetric strain. Default 1e-3.\n")
        ("control.compaction_substep_max", opt::value<int>(&p.control.compaction_substep_max)->default_value(2000),
         "Compaction flow SUBCYCLING: pore-pressure/porosity subcycles per mechanical step. "
         "0 = UNCAPPED auto: the pf-diffusion CFL (dt_compaction) never clamps the GLOBAL dt -- the global "
         "dt is set by the other limiters (Maxwell/elastic/advection/diffusion) and the compaction-flow system "
         "subcycles nsub = ceil(dt/(0.9*dt_compaction)) times, i.e. the count adapts each step to the ratio "
         "of the mechanical dt to the pf CFL. The total number of pf substeps over a run is fixed by "
         "dt_compaction alone, so auto costs no more compaction-flow work than any cap -- it only removes redundant "
         "mechanical steps. WARNING: uncapped auto is a PROVEN detonator at extreme ratios "
         "(R = 50 chimney, 2026-07-29: ~42,000 substeps/step at startup -> NaN at step 10 -- the "
         "frozen-solid operator splitting breaks long before that). "
         "1 = legacy behavior, dt_compaction clamps the global dt (no subcycling). "
         ">1 = auto with a CAP: the global dt may grow only up to compaction_substep_max*dt_compaction (the "
         "pointwise dt_compaction, unscaled by control.compaction_cfl_factor; the Anderson bound under "
         "control.compaction_pressure_solver = anderson) and nsub <= compaction_substep_max; the DEFAULT is 2000 (validated on the R = 50 chimney series; "
         "clamps dt instead of skipping work, so the cap costs nothing when it never binds). "
         ""
         "During the subcycles the solid state (stress, edvoldt, viscosity, mesh) is "
         "frozen (operator splitting; valid when dt_compaction << the solid timescale) and the solid melt "
         "eigenstrain uses the subcycle-time-averaged div(q).\n")
        ("control.compaction_cfl_factor", opt::value<double>(&p.control.compaction_cfl_factor)->default_value(1.0),
         "Multiplier on the pointwise pf-diffusion bound 0.5*h^2/D_h in dt_compaction: it changes only "
         "the subcycle count, not the compaction_substep_max ceiling or the compaction_dphi_frac caps. The "
         "linearized 3-sweep limit is 9-28x the bound (2D, compaction_yp_pair, rm-evp-f0 frames). Guard "
         "(compaction_pt_sweeps > 1, compaction_pt_tol > 0): each dt refresh moves the factor in use (.compaction "
         "sol_cfl_eff_fmin), at most 2x and within [1, factor], to put the PT residual at "
         "compaction_pt_tol/2 once it leaves [tol/4, tol]; unguarded, a factor > 1 warns. Default 1; "
         "validated on 2-D EVP pair runs with compaction_pt_sweeps >= 3 and compaction_dphi_frac > 0. Must be "
         ">= 1; above 8 warns.\n")
        ("control.compaction_pressure_solver", opt::value<std::string>()->default_value("picard"),
         "Pore-pressure solver per compaction-flow substep. picard (default): compaction_pt_sweeps fixed-point "
         "sweeps, substeps at the pointwise diffusion CFL times compaction_cfl_factor. anderson: one "
         "backward-Euler step per substep, solved by Anderson acceleration (depth 10) of the "
         "sweep map and stopped at compaction_pt_tol/4 of the pf increment, substeps capped by "
         "control.compaction_aa_max_cfl and the porosity-rate caps; a substep that misses control.compaction_aa_maxit "
         "is redone by Picard (.compaction sol_aa_fallback_fcount). anderson requires compaction_yp_pair, "
         "compaction_pt_tol > 0, compaction_pair_fs_form = no, and compaction_aa_max_cfl > 0 or compaction_dphi_frac > 0.\n")
        ("control.compaction_aa_max_cfl", opt::value<double>(&p.control.compaction_aa_max_cfl)->default_value(4.0),
         "Anderson path: cap each backward-Euler substep at this multiple of the pointwise "
         "diffusion bound 0.5*h^2/D_h. Longer steps lag fast pf transients and need more "
         "iterations. Default 4: on c22pwsrc0facet it keeps the trends of Picard at "
         "compaction_cfl_factor 4 at about its cost; larger caps run faster but shift the vapour peak "
         "and the extrusion onset. 0 = no cap (requires compaction_dphi_frac > 0; a fallback then takes "
         "up to dt/dt_compaction Picard sub-substeps). Must be >= 0.\n")
        ("control.compaction_aa_maxit", opt::value<int>(&p.control.compaction_aa_maxit)->default_value(100),
         "Anderson path: map evaluations before a non-converged substep is redone by the Picard "
         "path. The default 100 is an order above the counts at the default cap (<= 6 on "
         "c22pwsrc0facet); stiff uncapped substeps take ~100. Must be >= 1; 1 sends every "
         "substep to Picard (a test).\n")
;

    const char *thermal_boundary_help = "Thermal boundary: 0 insulated, 1 fixed temperature.";
    const char *thermal_value_help = "Fixed boundary temperature in K; defaults to surface_temperature (mantle_temperature at z0). "
         "Explicit face and legacy values at z0 or z1 must agree. "
         "It is applied at initialization, so a value that differs from the initial temperature is part "
         "of the initial state, not a thermal load; to heat a boundary at t > 0, restart with the new value.";
    // Only the top boundary holds a fixed temperature by default.
    for (int i = 0; i < nbdrytypes_hydro; ++i) {
        const std::string side = side_name[i];
        cfg.add_options()
            (("bc.tbc_" + side).c_str(), opt::value<int>(&p.bc.tbc[i])->default_value(i == iboundz1 ? 1 : 0),
             thermal_boundary_help)
            (("bc.tbc_val_" + side).c_str(), opt::value<double>(&p.bc.tbc_value[i])->default_value(std::numeric_limits<double>::quiet_NaN()),
             thermal_value_help)
            (("bc.tbc_reference_depth_" + side).c_str(), opt::value<double>(&p.bc.tbc_reference_depth[i])->default_value(0),
             "Reference depth in m below z=0 for a depth-dependent fixed temperature.")
            (("bc.tbc_adiabatic_" + side).c_str(), opt::value<bool>(&p.bc.tbc_adiabatic[i])->default_value(false),
             "For tbc=1, evaluate the prescribed temperature at the node's current depth. The "
             "logarithmic gradient alpha*g/Cp uses the adjacent materials weighted by facet measure. "
             "A node shared by fixed adiabatic faces uses one gradient. The heat equation has no "
             "adiabatic source, so rising material keeps its temperature in the absence of other heat terms.")
            ;
    }
    cfg.add_options()
        ("bc.surface_temperature", opt::value<double>(&p.bc.surface_temperature)->default_value(273),
         "Surface temperature (in Kelvin)")
        ("bc.mantle_temperature", opt::value<double>(&p.bc.mantle_temperature)->default_value(1600),
         "Mantle temperature (in Kelvin)")
        ("bc.has_bottom_temperature_bc", opt::value<bool>(&p.bc.has_bottom_temperature_bc)->default_value(false),
         "Fix bottom boundary temperature to bc.mantle_temperature (Dirichlet thermal BC)? Off, the base "
         "follows bc.tbc_z0 (default: zero-flux; it conducts).\n"
         "Migration (DEV, 2026-12-15): remeshing options 1 and 13 reset a zero-flux base to the bottom "
         "temperature at every remesh (master's rule); the branch kept its remapped value.")
        ("bc.hold_base_temperature", opt::value<bool>(&p.bc.hold_base_temperature)->default_value(false),
         "Private. Hold the bottom boundary at its initial temperature (no conduction update there; "
         "remeshing options 1 and 13 reset it as for bc.has_bottom_temperature_bc)?\n"
         "Migration (DEV, 2026-12-15): vbc_z0 = 1 or 3 with the Winkler foundation off held the base "
         "this way; master leaves that base free. Set this key to keep it held.")
        ("bc.has_winkler_foundation", opt::value<bool>(&p.bc.has_winkler_foundation)->default_value(true),
         "Using Winkler foundation for the bottom boundary? It carries a free z0 normal: an integer "
         "code becomes 0, and letters must give the normal as f.")
        ("bc.winkler_delta_rho", opt::value<double>(&p.bc.winkler_delta_rho)->default_value(0),
         "Excess density of the bottom Winkler foundation (in kg/m^3)")
        ("bc.datum_relax_steps", opt::value<int>(&p.bc.datum_relax_steps)->default_value(0),
         "Continuous datum reset of the Winkler base: every step each base node moves 1/N of its "
         "deflection back to z = -zlength, the column above following with a weight from 1 at "
         "the base to 0 at bc.datum_relax_depth (a re-zoning: stress and pf shift by the "
         "reference-pressure change), so a bottom-flattening remesh has nothing to snap "
         "(doc/dev/winkler-datum-reset.md). Material in the band moves up with its nodes. 0 = "
         "off. Requires bc.has_winkler_foundation and control.has_moving_mesh.")
        ("bc.datum_relax_depth", opt::value<double>(&p.bc.datum_relax_depth)->default_value(0),
         "Thickness [m] of the datum re-zoning band (weight 1 at the base, 0 at its top); 0 = 3 "
         "x mesh.resolution, the best width on the core-complex case (a single row loses minl "
         "and dt between remeshes; the whole column thins every row). Must be >= 0.")

        ("bc.has_elastic_foundation", opt::value<bool>(&p.bc.has_elastic_foundation)->default_value(false),
         "Using elastic foundation for the bottom boundary?")
        ("bc.elastic_foundation_constant", opt::value<double>(&p.bc.elastic_foundation_constant)->default_value(1e11),
         "Elastic constant for elastic foundation.")

        ("bc.has_water_loading", opt::value<bool>(&p.bc.has_water_loading)->default_value(true),
         "Applying water loading for top boundary that is below sea level? It carries a free z1 "
         "normal: an integer code becomes 0, and letters must give the normal as f.")

        ("bc.consistent_pressure_load", opt::value<bool>(&p.bc.consistent_pressure_load)->default_value(false),
         "Integrate water, Winkler and side-support pressure against the nodal shape functions "
         "on each boundary facet, clipping water loads at sea level. Applies at every timestep "
         "and when forming the force target across a remesh.")

        ("bc.sea_water_density", opt::value<double>(&p.bc.sea_water_density)->default_value(1030),
         "Density of the loading water (in kg/m^3). Used for the top-boundary "
         "water load, for the free-surface stress pin that must match it, and for the water "
         "in the initial stress, the side-wall supports and the Winkler base's reference column "
         "(control.ref_pressure_option), and for the water above the surface in "
         "mat.phase_change_pressure_option 1.")
        ;

    // pore pressure boundary condition
    const char *hydraulic_boundary_help = "Hydraulic boundary type. 0: no normal flow; "
         "1: hold the initial nodal pressure; 2: prescribed pressure; 3: prescribed Darcy flux. "
         "Types 2 and 3 use the face's value and period table. Y faces apply only in 3D.";
    for (int i = 0; i < nbdrytypes_hydro; ++i) {
        const std::string side = side_name[i];
        cfg.add_options()
            (("bc.hbc_" + side).c_str(), opt::value<int>(&p.bc.hbc_type[i])->default_value(hbc_no_flow),
             hydraulic_boundary_help)
            (("bc.hbc_val_" + side).c_str(), opt::value<double>(&p.bc.hbc_val[i])->default_value(0),
             "Face value at ratio 1: pressure in Pa for type 2 or outward Darcy flux in m/s for type 3.")
            (("bc.hbc_reference_depth_" + side).c_str(), opt::value<double>(&p.bc.hbc_reference_depth[i])->default_value(0),
             "Optional reference depth in m below z=0 for type 2. The face value gives pressure at this depth; "
             "the boundary pressure is evaluated at each node using the reference water density and gravity. "
             "The finite-density model uses the isothermal reservoir EOS at the fluid reference temperature.")
            (("bc.num_hbc_period_" + side).c_str(), opt::value<int>(&p.bc.num_hbc_period[i])->default_value(1),
             "Number of entries in the face's period table.")
            (("bc.hbc_period_" + side + "_time_in_yr").c_str(), opt::list()->default_value("[0]"),
             "Non-decreasing times in years. Repeated times give a step.")
            (("bc.hbc_period_" + side + "_ratio").c_str(), opt::list()->default_value("[1]"),
             "Multipliers of the face value, linear between times and held outside them. "
             "Pressure uses the end of each substep and flux uses the exact time average.")
            ;
    }

    cfg.add_options()
        // General stress (Neumann) boundary conditions
        ("bc.stress_bc_x0", opt::value<int>(&p.bc.stress_bc_x0)->default_value(0),
         "Stress boundary condition for the left/western side, with an integer code in bc.vbc_x0. "
         "0: none; 1, 2 or 3: the normal stress xx, yy or zz given by bc.stress_val_x0 (2D: 1 or 3). "
         "Codes 1 to 3 load each facet along the selected axis with the stress times that component of "
         "the facet's area-weighted outward normal, so an axis along the side loads tilted facets "
         "only. Code 4 applies stress along the actual normal of each facet. "
         "With letters in bc.vbc_x0, give a traction as t instead.")
        ("bc.stress_bc_x1", opt::value<int>(&p.bc.stress_bc_x1)->default_value(0),
         "Stress boundary condition for the right/eastern side, as for bc.stress_bc_x0")
        ("bc.stress_bc_y0", opt::value<int>(&p.bc.stress_bc_y0)->default_value(0),
         "Stress boundary condition for the front/southern side, as for bc.stress_bc_x0")
        ("bc.stress_bc_y1", opt::value<int>(&p.bc.stress_bc_y1)->default_value(0),
         "Stress boundary condition for the back/northern side, as for bc.stress_bc_x0")
        ("bc.stress_bc_z0", opt::value<int>(&p.bc.stress_bc_z0)->default_value(0),
         "Stress boundary condition for the bottom side, as for bc.stress_bc_x0")
        ("bc.stress_bc_z1", opt::value<int>(&p.bc.stress_bc_z1)->default_value(0),
         "Stress boundary condition for the top side, as for bc.stress_bc_x0")

        ("bc.stress_val_x0", opt::value<double>(&p.bc.stress_val_x0)->default_value(0.0),
         "Stress at the left/western side for bc.stress_bc_* (Pa, tension positive).")
        ("bc.stress_val_x1", opt::value<double>(&p.bc.stress_val_x1)->default_value(0.0),
         "Stress at the right/eastern side for bc.stress_bc_* (Pa, tension positive).")
        ("bc.stress_val_y0", opt::value<double>(&p.bc.stress_val_y0)->default_value(0.0),
         "Stress at the front/southern side for bc.stress_bc_* (Pa, tension positive).")
        ("bc.stress_val_y1", opt::value<double>(&p.bc.stress_val_y1)->default_value(0.0),
         "Stress at the back/northern side for bc.stress_bc_* (Pa, tension positive).")
        ("bc.stress_val_z0", opt::value<double>(&p.bc.stress_val_z0)->default_value(0.0),
         "Stress at the bottom side for bc.stress_bc_* (Pa, tension positive).")
        ("bc.stress_val_z1", opt::value<double>(&p.bc.stress_val_z1)->default_value(0.0),
         "Stress at the top side for bc.stress_bc_* (Pa, tension positive).")

        ("bc.vbc_x0", opt::value<std::string>(&p.bc.vbc_text[iboundx0])->default_value("1"),
         "Velocity boundary condition for the left/western side: an integer code or letters. A code "
         "holds these components, with values along the global axes:\n"
         "0: all components free;\n"
         "1: normal fixed at bc.vbc_val_x0, the others free;\n"
         "2: normal free, the others fixed at 0;\n"
         "3: normal fixed at bc.vbc_val_x0, the others fixed at 0;\n"
         "4: 3D: normal free, horizontal shear fixed at bc.vbc_val_x0, z fixed at 0; 2D: normal fixed "
         "at 0, z fixed at bc.vbc_val_x0;\n"
         "5: 3D only: normal fixed at 0, horizontal shear fixed at bc.vbc_val_x0, z fixed at 0;\n"
         "6: normal fixed at bc.vbc_val_x0, horizontal shear fixed at bc.vbc_val_x0_l, z free; 2D: "
         "normal fixed at bc.vbc_val_x0, z fixed at bc.vbc_val_x0_l;\n"
         "7: 3D only: normal fixed at bc.vbc_val_x0, horizontal shear fixed at 0, z free.\n"
         "Other codes set no component and are refused; 11 and 13 are for the n boundaries. On a side "
         "wall, a normal fixed at bc.vbc_val_x0 follows the period table and, in 2D, the depth "
         "profile; in 2D, code 3 on x0 also tapers it over the bottom shear zone.\n"
         "Or one letter per component of the side's frame (n, t_h, t_v): n is the outward normal, "
         "t_h = up x n (+x on the top and bottom) and t_v = n x t_h; here (-x, -y, +z), in 2D (-x, +z). "
         "'v' holds the component at its value in bc.vbc_val_x0, then a list such as '[1e-9, 0, 0]' "
         "(m/s along the frame axis, outward positive); 't' applies a traction of that value (Pa along "
         "the frame axis, outward and tension positive, per unit of the facet's actual area: on a "
         "facet tilted by a, 1/cos(a) times the vertical load of stress_bc_z1 = 3; the axes of a side "
         "wall or z side stay fixed where it bends, so the traction keeps its direction, and "
         "stress_bc_x0 = 4 gives a stress along each facet's normal instead); 'f' leaves it "
         "free. A free normal carries the side's support: on a side wall the reference pressure below "
         "the initial surface (control.ref_pressure_option), on z0 the Winkler foundation and on z1 "
         "water loading. A normal traction is the whole normal traction, without the support. On a side wall, only a held normal value "
         "follows the period table and, in 2D, the depth profile; in 2D, a held x0 normal also tapers "
         "over the bottom shear zone. With letters, "
         "bc.stress_bc_* is refused; give a traction as t.")
        ("bc.vbc_x1", opt::value<std::string>(&p.bc.vbc_text[iboundx1])->default_value("1"),
         "Type of boundary condition for the right/eastern side, as for bc.vbc_x0: an integer code or one letter per component of the frame (+x, +y, +z), in 2D (+x, +z)")
        ("bc.vbc_val_x0", opt::list()->scalar_too()->default_value("-1e-9"),
         "Value of boundary condition for the left/western side: with an integer code, one velocity (m/s) along the global axes; with letters, one value per letter along the frame axes (m/s for v, Pa for t, outward positive).")
        ("bc.vbc_val_x0_l", opt::value<double>(&p.bc.vbc_val_x0_l)->default_value(0),
         "Horizontal shear velocity for the left/western side with code 6 (m/s, along the global axis; in 2D, the z velocity); with letters, give it in the side's list instead")
        ("bc.vbc_val_division_x0_min", opt::value<double>(&p.bc.vbc_val_division_x0_min)->default_value(1.),
         "Ratio of first rate change division from the top to the right boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_division_x0_max", opt::value<double>(&p.bc.vbc_val_division_x0_max)->default_value(1.),
         "Ratio of second rate change division from the top to the right boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_x0_ratio0", opt::value<double>(&p.bc.vbc_val_x0_ratio0)->default_value(1.),
         "Ratio of the velocity at the surface of the left boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_x0_ratio1", opt::value<double>(&p.bc.vbc_val_x0_ratio1)->default_value(1.),
         "Ratio of the velocity at the vbc_val_division_x0_min of the left boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_x0_ratio2", opt::value<double>(&p.bc.vbc_val_x0_ratio2)->default_value(1.),
         "Ratio of the velocity at the vbc_val_division_x1_max of the left boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_x0_ratio3", opt::value<double>(&p.bc.vbc_val_x0_ratio3)->default_value(1.),
         "Ratio of the velocity at the bottom of the left boundary width (2D depth profile of a held normal)")

        ("bc.num_vbc_period_x0", opt::value<int>(&p.bc.num_vbc_period_x0)->default_value(1),
         "Number of points in the x0 velocity period table")
        ("bc.num_vbc_period_x1", opt::value<int>(&p.bc.num_vbc_period_x1)->default_value(1),
         "Number of points in the x1 velocity period table")
        ("bc.vbc_period_x0_time_in_yr", opt::list()->default_value("[1.e6]"),
         "Times of the x0 velocity period table '[t0, t1, ...]' (num_vbc_period_x0 of them, in yr, "
         "non-decreasing): the ratio is linear between them and constant outside; repeat a time "
         "for a step")
        ("bc.vbc_period_x1_time_in_yr", opt::list()->default_value("[1.e6]"),
         "Times of the x1 velocity period table (in yr), as for x0")
        ("bc.vbc_period_x0_ratio", opt::list()->default_value("[1.]"),
         "Ratio of vbc_val_x0 at each time of the x0 period table '[r0, r1, r2, ...]'. It scales "
         "the normal velocity only: tangential values (types 4 and 5, vbc_val_x0_l) stay constant")
        ("bc.vbc_period_x1_ratio", opt::list()->default_value("[1.]"),
         "Ratio of vbc_val_x1 at each time of the x1 period table, as for x0")

        ("bc.vbc_val_x1", opt::list()->scalar_too()->default_value("1e-9"),
         "Value of boundary condition for the right/eastern side: with an integer code, one velocity (m/s) along the global axes; with letters, one value per letter along the frame axes (m/s for v, Pa for t, outward positive).")
        ("bc.vbc_val_x1_l", opt::value<double>(&p.bc.vbc_val_x1_l)->default_value(0),
         "Horizontal shear velocity for the right/eastern side with code 6 (m/s, along the global axis; in 2D, the z velocity); with letters, give it in the side's list instead")
        ("bc.vbc_val_division_x1_min", opt::value<double>(&p.bc.vbc_val_division_x1_min)->default_value(1.),
         "Ratio of first rate change division from the top to the right boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_division_x1_max", opt::value<double>(&p.bc.vbc_val_division_x1_max)->default_value(1.),
         "Ratio of second rate change division from the top to the right boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_x1_ratio0", opt::value<double>(&p.bc.vbc_val_x1_ratio0)->default_value(1.),
         "Ratio of the velocity at the surface of the right boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_x1_ratio1", opt::value<double>(&p.bc.vbc_val_x1_ratio1)->default_value(1.),
         "Ratio of the velocity at the vbc_val_division_x0_min of the right boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_x1_ratio2", opt::value<double>(&p.bc.vbc_val_x1_ratio2)->default_value(1.),
         "Ratio of the velocity at the vbc_val_division_x1_max of the right boundary width (2D depth profile of a held normal)")
        ("bc.vbc_val_x1_ratio3", opt::value<double>(&p.bc.vbc_val_x1_ratio3)->default_value(1.),
         "Ratio of the velocity at the bottom of the right boundary width (2D depth profile of a held normal)")

        ("bc.vbc_y0", opt::value<std::string>(&p.bc.vbc_text[iboundy0])->default_value("0"),
         "Type of boundary condition for the southern side, as for bc.vbc_x0: an integer code or one letter per component of the frame (-y, +x, +z)")
        ("bc.vbc_y1", opt::value<std::string>(&p.bc.vbc_text[iboundy1])->default_value("0"),
         "Type of boundary condition for the northern side, as for bc.vbc_x0: an integer code or one letter per component of the frame (+y, -x, +z)")
        ("bc.vbc_val_y0", opt::list()->scalar_too()->default_value("0"),
         "Value of boundary condition for the southern side: with an integer code, one velocity (m/s) along the global axes; with letters, one value per letter along the frame axes (m/s for v, Pa for t, outward positive).")
        ("bc.vbc_val_y0_l", opt::value<double>(&p.bc.vbc_val_y0_l)->default_value(0),
         "Horizontal shear velocity for the southern side with code 6 (m/s, along the global axis); with letters, give it in the side's list instead")
        ("bc.vbc_val_y1", opt::list()->scalar_too()->default_value("0"),
         "Value of boundary condition for the northern side: with an integer code, one velocity (m/s) along the global axes; with letters, one value per letter along the frame axes (m/s for v, Pa for t, outward positive).")
        ("bc.vbc_val_y1_l", opt::value<double>(&p.bc.vbc_val_y1_l)->default_value(0),
         "Horizontal shear velocity for the northern side with code 6 (m/s, along the global axis); with letters, give it in the side's list instead")
        ("bc.num_vbc_period_y0", opt::value<int>(&p.bc.num_vbc_period_y0)->default_value(1),
         "Number of points in the y0 velocity period table (3D only)")
        ("bc.num_vbc_period_y1", opt::value<int>(&p.bc.num_vbc_period_y1)->default_value(1),
         "Number of points in the y1 velocity period table (3D only)")
        ("bc.vbc_period_y0_time_in_yr", opt::list()->default_value("[1.e6]"),
         "Times of the y0 velocity period table (in yr, 3D only), as for x0")
        ("bc.vbc_period_y1_time_in_yr", opt::list()->default_value("[1.e6]"),
         "Times of the y1 velocity period table (in yr, 3D only), as for x0")
        ("bc.vbc_period_y0_ratio", opt::list()->default_value("[1.]"),
         "Ratio of vbc_val_y0 at each time of the y0 period table (3D only), as for x0")
        ("bc.vbc_period_y1_ratio", opt::list()->default_value("[1.]"),
         "Ratio of vbc_val_y1 at each time of the y1 period table (3D only), as for x0")

        ("bc.vbc_z0", opt::value<std::string>(&p.bc.vbc_text[iboundz0])->default_value("0"),
         "Type of boundary condition for the bottom side, as for bc.vbc_x0: an integer code or one letter per component of the frame (-z, +x, -y), in 2D (-z, +x)")
        ("bc.vbc_z1", opt::value<std::string>(&p.bc.vbc_text[iboundz1])->default_value("0"),
         "Velocity boundary condition for the top side: an integer code or one letter per component "
         "of the frame (+z, +x, +y), in 2D (+z, +x). Code 8 is a rigid frictionless platen with "
         "one shared vertical velocity. Load it with bc.stress_bc_z1.")
        ("bc.vbc_val_z0", opt::list()->scalar_too()->default_value("0"),
         "Value of boundary condition for the bottom side: with an integer code, one velocity (m/s) along the global axes; with letters, one value per letter along the frame axes (m/s for v, Pa for t, outward positive).")
        ("bc.vbc_val_z1", opt::list()->scalar_too()->default_value("0"),
         "Value of boundary condition for the top side: with an integer code, one velocity (m/s) along the global axes; with letters, one value per letter along the frame axes (m/s for v, Pa for t, outward positive).")
        ("bc.vbc_val_z1_loading_period", opt::value<double>(&p.bc.vbc_val_z1_loading_period)->default_value(std::numeric_limits<double>::max()),
         "Time (s) after which bc.vbc_z1 no longer holds the velocity of the top side; a traction t "
         "stays.")

        ("bc.vbc_n0", opt::value<std::string>(&p.bc.vbc_text[iboundn0])->default_value("1"),
         "Type of boundary condition for slant boundary #0: 1, 3, 11 or 13, or letters as for bc.vbc_x0 in the frame of its normal in the starting mesh, "
         "which the run and its checkpoints keep: v on the normal with f or t on the tangents, v on every component with "
         "tangential values 0, or f or t on every component. A traction t turns with each facet where "
         "the boundary bends, so that a normal traction stays normal; side walls and z sides keep "
         "their axes.")
        ("bc.vbc_val_n0", opt::list()->scalar_too()->default_value("0"),
         "Value of boundary condition for slant boundary #0: with an integer code, "
         "one velocity (m/s) along the outward normal; with letters, one value per letter "
         "along the frame axes (m/s for v, Pa for t, outward positive)")
        ("bc.vbc_n1", opt::value<std::string>(&p.bc.vbc_text[iboundn1])->default_value("1"),
         "Type of boundary condition for slant boundary #1: 1, 3, 11 or 13, or letters as for bc.vbc_x0 in the frame of its normal in the starting mesh, "
         "which the run and its checkpoints keep: v on the normal with f or t on the tangents, v on every component with "
         "tangential values 0, or f or t on every component. A traction t turns with each facet where "
         "the boundary bends, so that a normal traction stays normal; side walls and z sides keep "
         "their axes.")
        ("bc.vbc_val_n1", opt::list()->scalar_too()->default_value("0"),
         "Value of boundary condition for slant boundary #1: with an integer code, "
         "one velocity (m/s) along the outward normal; with letters, one value per letter "
         "along the frame axes (m/s for v, Pa for t, outward positive)")
        ("bc.vbc_n2", opt::value<std::string>(&p.bc.vbc_text[iboundn2])->default_value("1"),
         "Type of boundary condition for slant boundary #2: 1, 3, 11 or 13, or letters as for bc.vbc_x0 in the frame of its normal in the starting mesh, "
         "which the run and its checkpoints keep: v on the normal with f or t on the tangents, v on every component with "
         "tangential values 0, or f or t on every component. A traction t turns with each facet where "
         "the boundary bends, so that a normal traction stays normal; side walls and z sides keep "
         "their axes.")
        ("bc.vbc_val_n2", opt::list()->scalar_too()->default_value("0"),
         "Value of boundary condition for slant boundary #2: with an integer code, "
         "one velocity (m/s) along the outward normal; with letters, one value per letter "
         "along the frame axes (m/s for v, Pa for t, outward positive)")
        ("bc.vbc_n3", opt::value<std::string>(&p.bc.vbc_text[iboundn3])->default_value("1"),
         "Type of boundary condition for slant boundary #3: 1, 3, 11 or 13, or letters as for bc.vbc_x0 in the frame of its normal in the starting mesh, "
         "which the run and its checkpoints keep: v on the normal with f or t on the tangents, v on every component with "
         "tangential values 0, or f or t on every component. A traction t turns with each facet where "
         "the boundary bends, so that a normal traction stays normal; side walls and z sides keep "
         "their axes.")
        ("bc.vbc_val_n3", opt::list()->scalar_too()->default_value("0"),
         "Value of boundary condition for slant boundary #3: with an integer code, "
         "one velocity (m/s) along the outward normal; with letters, one value per letter "
         "along the frame axes (m/s for v, Pa for t, outward positive)")
        
        ("bc.bottom_shear_zone_thickness", opt::value<double>(&p.bc.bottom_shear_zone_thickness)->default_value(0.),
         "Thickness of the bottom shear zone for ndims = 2 and bc.vbc_x0 = 3 or an x0 normal held by "
         "letters, in m: the x0 wall velocity tapers linearly to 0 from this height above the bottom "
         "down to the bottom. 0 disables it.")

        ("bc.surface_extrusion", opt::value<bool>(&p.bc.surface_extrusion)->default_value(false),
         "Compaction-flow surface extrusion: the melt that leaves through the free surface (the "
         "one-way Darcy valve at the top nodes) becomes every step a solid surface deposit of "
         "mat.mattype_extrusive, dh = h_melt*fluid_rho0/rho0[mat], fed through the sediment chain "
         "(node uplift, element correction, marker seeding). Ledger: .compaction led_extruded / "
         "led_deposit. Default off. doc/dev/compaction-flow-boundaries.md\n")
        ("bc.fix_bottom_porosity", opt::value<bool>(&p.bc.fix_bottom_porosity)->default_value(false),
         "Compaction-flow fixed-porosity reservoir base: (a) pin the BOUNDZ0 elements' phi to the "
         "background phi0 (or its material value under ic.porosity_blob_background_mat) every step, "
         "and (b) open the base to one-way Darcy inflow at the rate the pinned row carries. The "
         "pin alone is not a reservoir: a no-flux base drains a ~10*delta_c depletion layer. "
         "Refused under gravity for fluid_rho0 > rho0[mattype_ref], where the influx law drains. "
         "Default false (sealed no-flux base). Its top mirror is bc.fix_top_porosity.\n")
        ("bc.fix_top_porosity", opt::value<bool>(&p.bc.fix_top_porosity)->default_value(false),
         "Compaction-flow fixed-porosity free-surface band: pin the phi of var.top_elems (the support "
         "of the BOUNDZ1 nodes) to the background phi0 (or its material value) every (sub)step, "
         "clause (a) of bc.fix_bottom_porosity. Not conservative: booked to .compaction led_pinned_top "
         "(positive = deleted) and heat_melt_debit. It undoes the melt volume "
         "bc.surface_extrusion keeps, and a background at or below "
         "mat.percolation_threshold makes the band an impermeable lid. Default false.\n");

    cfg.add_options()
        ("ic.mattype_option", opt::value<int>(&p.ic.mattype_option)->default_value(0),
         "How to set the initial material type of markers?\n"
         "0: marker's mattype is determined by regional attribute (currently can be modified only in the code or in a poly file).\n"
         "1: marker's mattype is layered.\n"
         "101: custom mattype.\n"
         "936: from the Geodynamic World Builder world ic.gwb_filename (needs a build with usegwb=1): "
         "a marker takes mattype i where GWB composition i is at least 0.5, i < mat.num_materials. "
         "The world must define a material at every marker; a marker without one is an error.")
        ("ic.num_mattype_layers", opt::value<int>(&p.ic.num_mattype_layers)->default_value(2),
         "Number of material layers")
        ("ic.layer_mattypes", opt::list()->default_value("[0,1]"),
         "Material type of each material layer '[d0, d1, d2, ...]', each in [0, mat.num_materials-1]")
        ("ic.mattype_layer_depths", opt::list()->default_value("[0.5]"),
         "Depths of the interfaces of each material layer '[d0, d1, d2, ...]', d0<=d1<=d2..., (in unit of zlength)")
        ("ic.has_initial_remeshing", opt::value<bool>(&p.ic.has_initial_remeshing)->default_value(false),
         "Perform remeshing at the beginning (var.steps == param.mesh.quality_check_step_interval) "
         "of the simulation to optimize irregular mesh (meshing_elem_shape == 0)?")

         // weak zone

        ("ic.weakzone_option", opt::value<int>(&p.ic.weakzone_option)->default_value(1),
         "How to set the initial weak zone?\n"
         "0: no weak zone.\n"
         "1: planar weak zone with specified azimuth, inclination, halfwidth, min/max depth range, and center location.\n"
         "2: ellipsoidal weak zone with specified center location and semi-axes.\n"
         "3: Gaussian distribution point weak zone with specified center location and standard deviation.\n"
         "4: multiple planar segments; each segment uses the same parameters as option 1 but given as '[v0, v1, ...]' arrays.\n"
         "936: the fault features of the Geodynamic World Builder world ic.gwb_filename (needs a build with "
         "usegwb=1): weakzone_plstrain in the elements whose centroid lies in one.\n")
        ("ic.is_restarting_weakzone", opt::value<bool>(&p.ic.is_restarting_weakzone)->default_value(false),
         "Create a new weakzone when restarting?")
        ("ic.weakzone_plstrain", opt::value<double>(&p.ic.weakzone_plstrain)->default_value(0.1),
         "Initial plastic strain in the weak zone")
        ("ic.weakzone_azimuth", opt::value<double>(&p.ic.weakzone_azimuth)->default_value(0),
         "Azimuth angle (relative to +y axis) (in degree)")
        ("ic.weakzone_inclination", opt::value<double>(&p.ic.weakzone_inclination)->default_value(90),
         "Inclination angle (relative to horizontal plane) (in degree)")
        ("ic.weakzone_halfwidth", opt::value<double>(&p.ic.weakzone_halfwidth)->default_value(1.5),
         "Half-width of the weak zone (in unit of mesh.resolution)")
        ("ic.weakzone_y_min", opt::value<double>(&p.ic.weakzone_y_min)->default_value(0),
         "Y-direction range (between 0 and 1, in unit of mesh.ylength)")
        ("ic.weakzone_y_max", opt::value<double>(&p.ic.weakzone_y_max)->default_value(1),
         "Y-direction range (between 0 and 1, in unit of mesh.ylength)")
        ("ic.weakzone_depth_min", opt::value<double>(&p.ic.weakzone_depth_min)->default_value(0),
         "Depth upper (shallower) range (between 0 and 1, in unit of mesh.zlength)")
        ("ic.weakzone_depth_max", opt::value<double>(&p.ic.weakzone_depth_max)->default_value(1),
         "Depth lower (deeper) range (between 0 and 1, in unit of mesh.zlength)")
        ("ic.weakzone_xcenter", opt::value<double>(&p.ic.weakzone_xcenter)->default_value(0.5),
         "Location of weak zone center in x direction (between 0 and 1, in unit of mesh.xlength)")
        ("ic.weakzone_ycenter", opt::value<double>(&p.ic.weakzone_ycenter)->default_value(0.5),
         "Location of weak zone center in y direction (between 0 and 1, in unit of mesh.ylength)")
        ("ic.weakzone_zcenter", opt::value<double>(&p.ic.weakzone_zcenter)->default_value(0.5),
         "Location of weak zone center in z direction (between 0 and 1, in unit of mesh.zlength)")
        ("ic.weakzone_xsemi_axis", opt::value<double>(&p.ic.weakzone_xsemi_axis)->default_value(1e3),
         "Length of weak zone semi-axis in x direction (in meters)")
        ("ic.weakzone_ysemi_axis", opt::value<double>(&p.ic.weakzone_ysemi_axis)->default_value(1e3),
         "Length of weak zone semi-axis in y direction (in meters)")
        ("ic.weakzone_zsemi_axis", opt::value<double>(&p.ic.weakzone_zsemi_axis)->default_value(1e3),
         "Length of weak zone semi-axis in z direction (in meters)\n")
        ("ic.weakzone_standard_deviation", opt::value<double>(&p.ic.weakzone_standard_deviation)->default_value(1e3),
         "Standard deviation of Gaussian weak zone (in meters).\n"
         "Used as point-Gaussian std dev (option 3), as along-strike sigma (option 4), and across "
         "a fault for option 936 with ic.gwb_fault_is_gaussian.\n")
        ("ic.weakzone_gaussian_amplitude", opt::value<double>(&p.ic.weakzone_gaussian_amplitude)->default_value(0),
         "Amplitude of the Gaussian x-shift for weakzone_option=4 (in meters).\n"
         "The fault x-position is offset by A*exp(-(y-y0)^2/(2*sigma^2)) where\n"
         "A = weakzone_gaussian_amplitude and sigma = weakzone_standard_deviation.\n")

        // multi-segment planar weak zone (weakzone_option == 5)
        ("ic.weakzone_num_segments", opt::value<int>(&p.ic.weakzone_num_segments)->default_value(1),
         "Number of planar segments for multi-segment weak zone (weakzone_option=5)")
        ("ic.weakzone_segments_xcenter", opt::list()->default_value("[0.5]"),
         "X centers of each segment (between 0 and 1, in unit of mesh.xlength), '[v0, v1, ...]'")
        ("ic.weakzone_segments_ycenter", opt::list()->default_value("[0.5]"),
         "Y centers of each segment (between 0 and 1, in unit of mesh.ylength), '[v0, v1, ...]' (3D only)")
        ("ic.weakzone_segments_zcenter", opt::list()->default_value("[0.5]"),
         "Z centers of each segment (between 0 and 1, in unit of mesh.zlength), '[v0, v1, ...]'")
        ("ic.weakzone_segments_azimuth", opt::list()->default_value("[0]"),
         "Azimuth angles for each segment (in degrees), '[v0, v1, ...]'")
        ("ic.weakzone_segments_inclination", opt::list()->default_value("[90]"),
         "Inclination angles for each segment (in degrees), '[v0, v1, ...]'")
        ("ic.weakzone_segments_halfwidth", opt::list()->default_value("[1.5]"),
         "Half-widths for each segment (true perpendicular distance, in unit of mesh.resolution), '[v0, v1, ...]'")
        ("ic.weakzone_segments_x_min", opt::list()->default_value("[0]"),
         "X lower bound for each segment (between 0 and 1, in unit of mesh.xlength), '[v0, v1, ...]'")
        ("ic.weakzone_segments_x_max", opt::list()->default_value("[1]"),
         "X upper bound for each segment (between 0 and 1, in unit of mesh.xlength), '[v0, v1, ...]'")
        ("ic.weakzone_segments_depth_min", opt::list()->default_value("[0]"),
         "Depth upper (shallower) bound for each segment (between 0 and 1, in unit of mesh.zlength), '[v0, v1, ...]'")
        ("ic.weakzone_segments_depth_max", opt::list()->default_value("[1]"),
         "Depth lower (deeper) bound for each segment (between 0 and 1, in unit of mesh.zlength), '[v0, v1, ...]'")
        ("ic.weakzone_segments_y_min", opt::list()->default_value("[0]"),
         "Y lower bound for each segment (between 0 and 1, in unit of mesh.ylength), '[v0, v1, ...]' (3D only)")
        ("ic.weakzone_segments_y_max", opt::list()->default_value("[1]"),
         "Y upper bound for each segment (between 0 and 1, in unit of mesh.ylength), '[v0, v1, ...]' (3D only)\n")

        ("ic.temperature_option", opt::value<int>(&p.ic.temperature_option)->default_value(0),
         "How to set the initial temperature?\n"
         "0: uniform half-space cooling.\n"
         "1: continental thermal gradient.\n"
         "2: equilibrium temperature for crustal radiogenic heating.\n"
         "3: continental thermal gradient with a mantle adiabat. With bc.tbc_adiabatic_z0, uses "
         "mat.mattype_asthenosphere and the face's reference temperature and depth. Otherwise uses "
         "alpha/c_p = 4e-8 kg/J and bc.mantle_temperature at z=0.\n"
         "4: uniform ic.temperature_background plus a Gaussian anomaly.\n"
         "5: linear conduction from bc.surface_temperature at the top to bc.mantle_temperature\n"
         "   at the bottom (mesh.zlength), plus the same Gaussian anomaly.\n"
         "91: the temperature at the nodes of another mesh (ic.Nodes_filename, ic.Connectivity_filename,\n"
         "    ic.Temp_filename), interpolated to the nodes; blank lines and lines starting with # are\n"
         "    skipped.\n"
         "104: linear geothermal gradient, bc.surface_temperature at z = 0 to bc.mantle_temperature "
         "at z = -mesh.zlength, the profile control.ref_pressure_option = 3 assumes. Pair it with "
         "bc.has_bottom_temperature_bc = yes to hold it: a free base is zero-flux.\n"
         "     Private. Migration (DEV, 2026-12-14): it was option 4, which master now uses.\n"
         "936: from the Geodynamic World Builder world ic.gwb_filename (needs a build with usegwb=1).\n")

        // for temperature_option = 0
	    ("ic.oceanic_plate_age_in_yr", opt::value<double>(&p.ic.oceanic_plate_age_in_yr)->default_value(60e6),
         "Age of the oceanic plate (in years), used for the temperature profile on the plate.\n")
        // for temperature_option = 2
        ("ic.num_radiogenic_heat_layer", opt::value<int>(&p.ic.nhlayer)->default_value(1),
         "Number of radiogenic heat layers")
        ("ic.radiogenic_heat_boundry", opt::list()->default_value("[-1,-1]"),
        "The layer boundry of radiogenic heating from the top to the bottom (depth -> positive, in meters).\n"
        "Using -1 to indicate the top and bottom of the model.\n")
        ("ic.radiogenic_heat_mat_in_layer",  opt::list()->default_value("[0]"),
        "The material type of radiogenic heating in each layer (one value: the same in every layer).\n")
        // for temperature_option = 1 and 2
        ("ic.radiogenic_folding_depth", opt::value<double>(&p.ic.radiogenic_folding_depth)->default_value(10.e3),
         "Radiogenic folding depth (in meters), used for the temperature profile on the plate.\n")
        // for temperature_option = 1
        ("ic.radiogenic_heating_of_crust", opt::value<double>(&p.ic.radiogenic_heating_of_crust)->default_value(1.e-9),
         "Radiogenic heating of crust (in W/kg), used for the temperature profile on the plate.\n")
        ("ic.continental_plate_age_in_yr", opt::value<double>(&p.ic.continental_plate_age_in_yr)->default_value(100.e6),
         "Age of the continental plate (in years), used for the temperature profile on the plate.\n")
        ("ic.radiogenic_crustal_thickness", opt::value<double>(&p.ic.radiogenic_crustal_thickness)->default_value(30.e3),
         "Radiogenic crustal thickness (in meters), used for the temperature profile on the plate.\n")
        ("ic.lithospheric_thickness", opt::value<double>(&p.ic.lithospheric_thickness)->default_value(100.e3),
         "Lithospheric thickness (in meters), used for the temperature profile on the plate.\n")
         // for temperature_option = 3
        ("ic.radiogenic_heat_dome_center_x", opt::value<double>(&p.ic.radiogenic_heat_dome_center_x)->default_value(0.5),
         "x of center of geothermal dome, used for the temperature profile on the plate.\n")
        ("ic.radiogenic_heat_dome_center_y", opt::value<double>(&p.ic.radiogenic_heat_dome_center_y)->default_value(0.5),
         "y of center of geothermal dome, used for the temperature profile on the plate.\n")
        ("ic.surface_heat_flux", opt::value<double>(&p.ic.surface_heat_flux)->default_value(70e-3),
         "surface heat flux, used for the temperature profile on the plate.\n")
        ("ic.radiogenic_heat_dome_amplitude", opt::value<double>(&p.ic.radiogenic_heat_dome_amplitude)->default_value(0),
         "Dome amplitude, used for the temperature profile on the plate.\n")
        ("ic.radiogenic_heat_dome_width", opt::value<double>(&p.ic.radiogenic_heat_dome_width)->default_value(0),
         "Dome half width, used for the temperature profile on the plate.\n")
        ("ic.radiogenic_heat_dome_width_y", opt::value<double>(&p.ic.radiogenic_heat_dome_width_y)->default_value(0),
         "Dome half width in y-axis, used for the temperature profile on the plate (3D).\n"
         " 0: Isotropic (uses radiogenic_heat_dome_width for both axes).\n"
         ">0: Specific width for y-axis (elliptical dome).\n"
         "<0: Infinite width; thermal profile is uniform along y-axis (ridge/hinge).\n")
        ("ic.radiogenic_heat_dome_azimuth", opt::value<double>(&p.ic.radiogenic_heat_dome_azimuth)->default_value(0),
         "Dome azimuth (rotation angle), used for the temperature profile on the plate (in degree) (3D).\n")

        // for temperature_option, mattype_option and/or weakzone_option = 936
        ("ic.gwb_filename", opt::value<std::string>(&p.ic.gwb_filename)->default_value(""),
         "Geodynamic World Builder world (.wb) for ic.temperature_option, ic.mattype_option "
         "and/or ic.weakzone_option 936. It is queried at each node, marker and element "
         "centroid of the initial mesh at depth -z; a 2D DES model needs a world with a cross "
         "section, x running along it.")
        ("ic.gwb_fault_is_gaussian", opt::value<bool>(&p.ic.gwb_fault_is_gaussian)->default_value(false),
         "For ic.weakzone_option 936. no: every element in a GWB fault gets weakzone_plstrain. "
         "yes: an element in a fault gets weakzone_plstrain * exp(-d^2 / (2 sigma^2)), d being "
         "its centroid's distance from the fault's plane and sigma ic.weakzone_standard_deviation; "
         "the fault's GWB thickness still bounds the zone, so make it about 4 to 6 sigma. The "
         "world's faults then need distinct names.\n")

        ("ic.temperature_background", opt::value<double>(&p.ic.temperature_background)->default_value(273),
         "Uniform background temperature in K for temperature_option=4.")
        ("ic.temperature_anomaly_amplitude", opt::value<double>(&p.ic.temperature_anomaly_amplitude)->default_value(0),
         "Gaussian temperature amplitude in K.")
        ("ic.temperature_anomaly_xcenter", opt::value<double>(&p.ic.temperature_anomaly_xcenter)->default_value(0),
         "Gaussian thermal anomaly x coordinate in m.")
        ("ic.temperature_anomaly_ycenter", opt::value<double>(&p.ic.temperature_anomaly_ycenter)->default_value(0),
         "Gaussian thermal anomaly y coordinate in m.")
        ("ic.temperature_anomaly_zcenter", opt::value<double>(&p.ic.temperature_anomaly_zcenter)->default_value(0),
         "Gaussian thermal anomaly z coordinate in m.")
        ("ic.temperature_anomaly_xwidth", opt::value<double>(&p.ic.temperature_anomaly_xwidth)->default_value(1),
         "Positive x distance in m at which the Gaussian falls to 1/e of its peak.")
        ("ic.temperature_anomaly_ywidth", opt::value<double>(&p.ic.temperature_anomaly_ywidth)->default_value(1),
         "Positive y distance in m at which the Gaussian falls to 1/e of its peak.")
        ("ic.temperature_anomaly_zwidth", opt::value<double>(&p.ic.temperature_anomaly_zwidth)->default_value(1),
         "Positive z distance in m at which the Gaussian falls to 1/e of its peak.")

        // for temperature_option = 91
        ("ic.Temp_filename", opt::value<std::string>(&p.ic.Temp_filename)->default_value("Thermal.dat"),
         "Temperatures for ic.temperature_option = 91: one per line, in the order of the nodes of "
         "ic.Nodes_filename. At points outside the source mesh, use its nearest node.\n")
        ("ic.Nodes_filename", opt::value<std::string>(&p.ic.Nodes_filename)->default_value("Coord.dat"),
         "Nodes of the mesh for ic.temperature_option = 91: x z (2D) or x y z (3D) per line.\n")
        ("ic.Connectivity_filename", opt::value<std::string>(&p.ic.Connectivity_filename)->default_value("Connectivity.dat"),
         "Elements of the mesh for ic.temperature_option = 91: 3 (2D) or 4 (3D) node numbers per "
         "line, counted from 0 in the order of ic.Nodes_filename, in either orientation.\n")

        ("ic.isostasy_adjustment_time_in_yr", opt::value<double>(&p.ic.isostasy_adjustment_time_in_yr)->default_value(0),
         "Time for spinning up isostasy adjustment.\n")
        
        ("ic.undrained_uniaxial_load", opt::value<double>(&p.ic.undrained_uniaxial_load)->default_value(0.0),
         "Compressive uniaxial load in Pa for pore_pressure_option=0. Initializes the uniform "
         "undrained pressure increment of a laterally confined column using a reference material. "
         "Set a top traction to load the solid. With a pore saturation law, every loaded node must stay "
         "at or above the air entry pressure.")
        ("ic.excess_pore_pressure", opt::value<double>()->default_value(0.0),
         "Legacy alias for ic.undrained_uniaxial_load.")
        ("ic.pore_pressure_option", opt::value<int>(&p.ic.pore_pressure_option)->default_value(0),
         "Initial pressure: 0 hydrostatic plus the undrained response to ic.undrained_uniaxial_load, "
         "1 linear over the mesh x extent between prescribed face pressures, 2 uniform, "
         "3 lithostatic (compaction flow only, which reads 0 or 3: the element fluid pressure "
         "starts at the reference lithostat instead of the fluid column; required with the "
         "bulk-Maxwell volumetric relaxation, whose solid mean stress relaxes toward -pf on "
         "tau_b = zeta/K, so a hydrostatic start compacts the column).")
        ("ic.pore_pressure_value", opt::value<double>(&p.ic.pore_pressure_value)->default_value(0),
         "Uniform initial pressure in Pa for pore_pressure_option=2.")
        ("ic.porosity_option", opt::value<int>()->default_value(0),
         "Porosity initialization: 0 by material type.")
        ("ic.porosity_by_mattype", opt::list()->default_value("[0.0]"),
         "Initial pore volume fraction, one value for all materials or one per material. "
         "Defaults to mat.reference_porosity when supplied, otherwise zero.")
        ("ic.hydrostatic_head", opt::value<double>(&p.ic.hydrostatic_head)->default_value(0),
         "Hydrostatic zero-pressure elevation in m for pore_pressure_option=0. Pressure is rho_f*g*(hydrostatic_head - z).")
         ("ic.has_body_force_adjustment", opt::value<bool>(&p.ic.has_body_force_adjustment)->default_value(false),
         "With control.has_PT, solve for an initial stress in equilibrium before the first step. "
         "Boundary tractions (stress_bc_* and t) are left out of that solve and apply from the first "
         "step.")
        ("ic.initial_stress_option", opt::value<int>(&p.ic.initial_stress_option)->default_value(0),
         "How to initialize stress?\n"
         "0: lithostatic stress and strain from gravity; zero stress when gravity = 0.\n"
         "1: prescribe a homogeneous absolute Cauchy stress tensor; requires gravity=0.\n")
#ifdef THREED
        ("ic.initial_stress", opt::list()->default_value("[0,0,0,0,0,0]"),
         "Homogeneous absolute Cauchy stress [sxx,syy,szz,sxy,sxz,syz] in Pa; "
         "compression is negative.")
#else
        ("ic.initial_stress", opt::list()->default_value("[0,0,0]"),
         "Homogeneous absolute Cauchy stress [sxx,szz,sxz] in Pa; compression is "
         "negative. Plane strain initializes syy=(sxx+szz)/2.")
#endif

        ("ic.bot_perturb_type", opt::value<int>(&p.ic.bot_perturb_type)->default_value(0),
         "Bottom temperature perturbation type: 0=none, 1=Gaussian, 2=rectangular box, 3=both.\n")
        ("ic.bot_gauss_amplitude", opt::value<double>(&p.ic.bot_gauss_amplitude)->default_value(0.0),
         "Gaussian perturbation amplitude (K at peak; default 0.0).\n")
        ("ic.bot_gauss_x_center", opt::value<double>(&p.ic.bot_gauss_x_center)->default_value(0.5),
         "Gaussian x center as fraction of domain width [0,1]; default 0.5.\n")
        ("ic.bot_gauss_x_width", opt::value<double>(&p.ic.bot_gauss_x_width)->default_value(0.1),
         "Gaussian x sigma as fraction of domain width; default 0.1.\n")
        ("ic.bot_gauss_y_center", opt::value<double>(&p.ic.bot_gauss_y_center)->default_value(0.5),
         "Gaussian y center as fraction of domain y-extent [0,1] (3D only); default 0.5.\n")
        ("ic.bot_gauss_y_width", opt::value<double>(&p.ic.bot_gauss_y_width)->default_value(0.1),
         "Gaussian y sigma as fraction of domain y-extent (3D only); default 0.1.\n")
        ("ic.bot_gauss_z_center", opt::value<double>(&p.ic.bot_gauss_z_center)->default_value(0.0),
         "Gaussian z center as fraction from bottom [0,1]; default 0.0.\n")
        ("ic.bot_gauss_z_width", opt::value<double>(&p.ic.bot_gauss_z_width)->default_value(0.1),
         "Gaussian z sigma as fraction of domain depth; default 0.1.\n")
        ("ic.bot_rect_amplitude", opt::value<double>(&p.ic.bot_rect_amplitude)->default_value(0.0),
         "Rectangular box perturbation amplitude (K step increase; default 0.0).\n")
        ("ic.bot_rect_x1", opt::value<double>(&p.ic.bot_rect_x1)->default_value(0.48),
         "Rectangular box x start as fraction of domain width [0,1]; default 0.48.\n")
        ("ic.bot_rect_x2", opt::value<double>(&p.ic.bot_rect_x2)->default_value(0.52),
         "Rectangular box x end as fraction of domain width [0,1]; default 0.52.\n")
        ("ic.bot_rect_y1", opt::value<double>(&p.ic.bot_rect_y1)->default_value(0.48),
         "Rectangular box y start as fraction of domain y-extent [0,1] (3D only); default 0.48.\n")
        ("ic.bot_rect_y2", opt::value<double>(&p.ic.bot_rect_y2)->default_value(0.52),
         "Rectangular box y end as fraction of domain y-extent [0,1] (3D only); default 0.52.\n")
        ("ic.bot_rect_z1", opt::value<double>(&p.ic.bot_rect_z1)->default_value(0.0),
         "Rectangular box z start as fraction from bottom [0,1]; default 0.0.\n")
        ("ic.bot_rect_z2", opt::value<double>(&p.ic.bot_rect_z2)->default_value(0.5),
         "Rectangular box z end as fraction from bottom [0,1]; default 0.5.\n")

        // Initial melt-fraction (porosity) blob: circle (2D) / sphere (3D).
        ("ic.has_porosity_blob", opt::value<bool>(&p.ic.has_porosity_blob)->default_value(false),
         "Enable the initial porosity blob (default profile: finite-amplitude magma "
         "solitary wave; set ic.porosity_blob_gaussian = yes for a Gaussian). The default parameters give a "
         "domain-centered circle (2D) / sphere (3D); overwrites the melt-model phi where applied.\n")
        ("ic.porosity_blob_amplitude", opt::value<double>(&p.ic.porosity_blob_amplitude)->default_value(0.1),
         "Porosity blob: peak porosity anomaly above the background phi0 (both profiles; see "
         "ic.porosity_blob_gaussian). With compaction flow, background + amplitude must be < 1.\n")
        ("ic.porosity_blob_background", opt::value<double>(&p.ic.porosity_blob_background)->default_value(0.0),
         "Porosity blob: uniform background porosity phi0 added everywhere; default 0. "
         "Compaction flow requires > 0 (it sets the compaction length).\n")
        ("ic.porosity_blob_background_mat", opt::list()->default_value("[]"),
         "Per-material background porosity '[b0, b1, ...]' (one per material, or one value "
         "broadcast); empty (default) = ic.porosity_blob_background everywhere. Each element takes "
         "the value of its dominant marker material, with the blob anomaly on top; the phi pins "
         "pull toward it too. The scalar porosity_blob_background stays the reference of the "
         "solitary-wave seed and delta_c. A material at or below mat.percolation_threshold is a "
         "percolation barrier (doc/dev/compaction-flow-yp-pair.md).\n")
        ("ic.pore_pressure_offset", opt::value<double>(&p.ic.pore_pressure_offset)->default_value(0.0),
         "Compaction-flow fluid-pressure IC: uniform offset [Pa] added everywhere. With the top-row "
         "Dirichlet pin (re-imposed from step 1) this creates a STEP boundary condition -- the "
         "pf-diffusion erfc benchmark (T1.5). Default 0.\n")
        ("ic.porosity_blob_x_center", opt::value<double>(&p.ic.porosity_blob_x_center)->default_value(0.5),
         "Porosity blob: center x as a fraction of domain width [0,1]; default 0.5 (center).\n")
        ("ic.porosity_blob_y_center", opt::value<double>(&p.ic.porosity_blob_y_center)->default_value(0.5),
         "Porosity blob: center y as a fraction of domain width [0,1] (3D only); default 0.5.\n")
        ("ic.porosity_blob_z_center", opt::value<double>(&p.ic.porosity_blob_z_center)->default_value(0.5),
         "Porosity blob: center z as a fraction from the bottom [0,1]; default 0.5 (mid-depth).\n")
        ("ic.porosity_blob_radius", opt::value<double>(&p.ic.porosity_blob_radius)->default_value(0.15),
         "Porosity blob: Gaussian sigma as a fraction of the vertical extent (used only when "
         "porosity_blob_gaussian = true; the solitary-wave profile sets its own width).\n")
        ("ic.porosity_blob_eta_s", opt::value<double>(&p.ic.porosity_blob_eta_s)->default_value(0.0),
         "Porosity blob: background matrix (solid) viscosity used for the solitary-wave compaction length "
         "delta_c = sqrt(zeta*k/eta_f). <=0 falls back to mat.min_viscosity, which is correct only for "
         "an isoviscous run; for a variable-viscosity run set this to the actual background viscosity "
         "at the blob.\n")
        ("ic.porosity_blob_1d_column", opt::value<bool>(&p.ic.porosity_blob_1d_column)->default_value(false),
         "Porosity blob shape: false (default) => localized radial blob (circle in 2D / sphere in 3D); "
         "true => horizontally-uniform 1-D column (vertical distance only) for a strict 1-D solitary-"
         "wave transport test.\n")
        ("ic.porosity_blob_perturb", opt::value<double>(&p.ic.porosity_blob_perturb)->default_value(0.0),
         "Porosity blob: lateral seed amplitude eps for the 1-D column (porosity_blob_1d_column = yes): "
         "the column's anomaly is multiplied by (1 + eps*S), S a normalized sum of "
         "porosity_blob_perturb_modes horizontal sine modes with deterministic phases, so a "
         "channel-spacing test can select a wavelength. 0 (default) = off. Keep "
         "eps*sqrt(N*(NDIMS-1)) < 1 or the band inverts locally. With the seed on, the peak is "
         "amplitude*(1 + eps*max S), and the cfg is not a wave-speed benchmark.\n")
        ("ic.porosity_blob_perturb_modes", opt::value<int>(&p.ic.porosity_blob_perturb_modes)->default_value(8),
         "Porosity blob: number N of horizontal sine modes in the lateral seed (wavelengths L/1 .. "
         "L/N, L = domain width); choose N so the band straddles the expected pattern "
         "wavelength. Fixed physical wavelengths, so two resolutions sample the same seed while "
         "L/N stays resolved (below ~4 elements per wavelength warns).\n")
        ("ic.porosity_blob_gaussian", opt::value<bool>(&p.ic.porosity_blob_gaussian)->default_value(false),
         "Porosity blob profile: false (default) => finite-amplitude magma solitary wave, amplitude "
         "ratio A = 1 + amplitude/background, width set by the compaction length; true => "
         "Gaussian phi = background + amplitude*exp(-r^2/(2*sigma^2)), sigma = "
         "porosity_blob_radius*vertical_extent.\n")

        ;

    cfg.add_options()
        ("mat.rheology_type", opt::value<std::string>()->required(),
         "Type of rheology, either 'elastic', 'viscous' (experimental), 'maxwell', "
         "'elasto-plastic', 'elasto-visco-plastic', "
         "'elasto-plastic-rate-state-friction', or 'elasto-visco-plastic-rate-state-friction' "
         "(short '-rsf' aliases are also accepted). The Duvaut-Lions types 'elasto-duvautlions', "
         "'elasto-visco-duvautlions', 'elasto-duvautlions-rate-state-friction' and "
         "'elasto-visco-duvautlions-rate-state-friction' (also '-rsf') relax the plastic return of "
         "the matching plastic type over mat.duvaut_lions_time, a numerical regularization of "
         "the shear-band width.")
        ("mat.is_plane_strain", opt::value<bool>(&p.mat.is_plane_strain)->default_value(false),
         "Use plane-strain constitutive updates in 2D: every rheology carries the out-of-plane "
         "stress (zero out-of-plane strain). The EVP J2, the activation-volume pressure and the "
         "phase-change pressure include it; the hydraulic mean-stress source and the derived stress "
         "outputs ('stress I', 'stress II', 's1', 's3', 'effective viscosity') stay in-plane.\n")
        ("mat.ti_axis", opt::list(),
         "Transverse-isotropy symmetry axis [x,y,z], one triplet for all materials or one per "
         "material (default [0,0,1]). It stays fixed in model coordinates as the material deforms or rotates.")
        ("mat.ti_stiffness", opt::list(),
         "Love's TI stiffnesses in Pa [A=C11, C=C33, L=C44, N=C66, F=C13] in the axis frame, one set for all "
         "materials or one per material. They set bulk_modulus and shear_modulus, which must be omitted.")
        ("mat.ti_viscosity_ratios", opt::list(),
         "Dimensionless Maxwell viscosity multipliers [axis-containing shear, in-plane shear, axial "
         "extension], one triplet for all materials or one per material. Omit for isotropic viscosity.")
        ("mat.ti_permeability_ratios", opt::list(),
         "Dimensionless multipliers of hydraulic_perm [in-plane, along ti_axis], one pair for all "
         "materials or one per material.")
        ("mat.permeability_factor_tensor", opt::list(),
         "Dimensionless multipliers of hydraulic_perm in model coordinates [xx,yy,zz,xy,xz,yz], one "
         "tensor for all materials or one per material. Use instead of ti_permeability_ratios.")
        ("mat.ti_conductivity_ratios", opt::list(),
         "Dimensionless multipliers of therm_cond [in-plane, along ti_axis], one pair for all "
         "materials or one per material.")
        ("mat.conductivity_factor_tensor", opt::list(),
         "Dimensionless multipliers of therm_cond in model coordinates [xx,yy,zz,xy,xz,yz], one "
         "tensor for all materials or one per material. Use instead of ti_conductivity_ratios.")

        ("mat.phase_change_option", opt::value<int>(&p.mat.phase_change_option)->default_value(0),
         "What kind of phase changes?\n"
         "0: no phase changes.\n"
         "1: simple rules of subduction-related phase changes. See simple_subduction() in phasechanges.cxx for more details.\n"
         "3: subduction phase-change rule engine (see subduction_phase_changes() in phasechanges.cxx). A marker "
         "converts to a metamorphic product when it crosses a pressure-temperature reaction boundary (pressure: "
         "see mat.phase_change_pressure_option; depth: below the local "
         "surface; chlorite-out and the first two sediment steps read depth only); each transition "
         "activates only when its target mat.mattype_* is set to a distinct material and its switch is on "
         "(mat.has_eclogitization and mat.has_serpentinization default on, mat.has_hydrous_mantle_dehydration "
         "and mat.has_sediment_metamorphism off). Transitions: oceanic crust->"
         "eclogite (Hacker 2003), mantle<->serpentinite (Ulmer & Trommsdorff 1995; serpentinization also needs "
         "wet crust -- oceanic crust, sediment or sedimentary rock -- within mat.serpentinization_thickness below "
         "the marker, and no deeper than mat.serpentinization_max_depth), "
         "hydrous mantle->mantle (Grove 2009), and "
         "sediment->sedimentary rock->metasediment->schist (compaction uses geoflac's unsourced thresholds, "
         "the next step Montanez & Crossey 2017, the last Wei 2004).\n"
         "101: custom phase changes (custom_phase_change() in phasechanges.cxx).")
        ("mat.phase_change_pressure_option", opt::value<int>(&p.mat.phase_change_pressure_option)->default_value(0),
         "The pressure the mat.phase_change_option 3 rules read (options 1 and 101 always use ref_pressure()).\n"
         "0: the mean stress of the marker's element, compression positive; in plane strain it includes the out-of-plane stress. Tectonic "
         "over- and underpressure move the reaction boundaries.\n"
         "1: the reference pressure, ref_pressure() (control.ref_pressure_option), at the marker's depth below "
         "the local surface. The phase diagrams are drawn for a lithostat, and geoflac reads one. With "
         "bc.has_water_loading it adds the weight of the water above that surface, unattenuated, as that "
         "depth is columnar.")
        ("mat.num_materials", opt::value<int>(&p.mat.nmat)->default_value(1),
         "Number of material types")
        ("mat.mattype_ref", opt::value<int>(&p.mat.mattype_ref)->default_value(0),
         "Index of reference material. For compute_dt(), compute_mass() and ref_pressure()")
        ("mat.mattype_mantle", opt::value<int>(&p.mat.mattype_mantle)->default_value(0),
         "Index of mantle material. For continental thermal gradient. With mat.phase_change_option 3: what "
         "serpentinizes above the slab and what serpentinite and hydrous mantle dehydrate to; no rule may "
         "start from it, and it must be set in the cfg when option 3 reads it.")
        ("mat.mattype_depleted_mantle", opt::value<int>(&p.mat.mattype_depleted_mantle)->default_value(0),
         "Index of depleted mantle material. Unused: no phase change reads it.")
        ("mat.mattype_meltable", opt::value<int>(&p.mat.mattype_meltable)->default_value(0),
         "Index of the meltable material of fluid_source.melting_law (katz: the fertile mantle): "
         "an element's marker share of it scales its equilibrium melt fraction. Default 0.")
        ("mat.mattype_continental_crust", opt::value<int>(&p.mat.mattype_continental_crust)->default_value(-1),
         "Index of continental crust. Read only by the continental geotherm (ic.temperature_option 1), "
         "which needs it in [0, mat.num_materials). Default -1 (unset).")
        ("mat.mattype_oceanic_crust", opt::value<int>(&p.mat.mattype_oceanic_crust)->default_value(-1),
         "Index of oceanic crust. Read only by mat.phase_change_option 3: the source of the eclogite "
         "rule (with mat.has_eclogitization) and wet crust for the serpentinization grid (with "
         "mat.has_serpentinization); either needs it in [0, mat.num_materials). Default -1 (unset).")
        ("mat.mattype_serpentinite", opt::value<int>(&p.mat.mattype_serpentinite)->default_value(-1),
         "Index of serpentinite material, for mat.phase_change_option 3 with mat.has_serpentinization: what "
         "mantle above the slab turns into, and the source of serpentinite->mantle dehydration. Default -1 "
         "(unset); with serpentinization on it must be in [0, mat.num_materials) and distinct from "
         "mattype_mantle and the wet-crust materials (mattype_oceanic_crust, mattype_sediment, and "
         "mattype_sediment_rock when set).")
        ("mat.mattype_eclogite", opt::value<int>(&p.mat.mattype_eclogite)->default_value(-1),
         "Index of eclogite material. For the mat.phase_change_option 3 rule engine: oceanic-crust markers past the "
         "basalt->eclogite P-T boundary (Hacker 2003) convert to this. Default -1 (unset); must be set while "
         "mat.has_eclogitization is on.")
        ("mat.mattype_hydrous_mantle", opt::value<int>(&p.mat.mattype_hydrous_mantle)->default_value(-1),
         "Index of hydrous (chlorite-bearing) mantle material. For mat.phase_change_option 3: dehydrates to "
         "mattype_mantle above the chlorite-out boundary (Grove et al. 2009). Default -1 (unset); must be set while "
         "mat.has_hydrous_mantle_dehydration is on.")
        ("mat.mattype_sediment_rock", opt::value<int>(&p.mat.mattype_sediment_rock)->default_value(-1),
         "Index of consolidated sedimentary-rock material. For mat.phase_change_option 3: mattype_sediment compacts to "
         "this, which then metamorphoses to mattype_metasediment; when set, it is also wet crust for the "
         "serpentinization grid. Default -1 (unset); must be set while mat.has_sediment_metamorphism is on.")
        ("mat.mattype_metasediment", opt::value<int>(&p.mat.mattype_metasediment)->default_value(-1),
         "Index of metamorphic-sediment material. For mat.phase_change_option 3: mattype_sediment_rock -> this -> "
         "mattype_schist. Default -1 (unset); must be set while mat.has_sediment_metamorphism is on.")
        ("mat.mattype_schist", opt::value<int>(&p.mat.mattype_schist)->default_value(-1),
         "Index of schist material. For mat.phase_change_option 3: mattype_metasediment dehydrates to this "
         "(Wei et al. 2004). Default -1 (unset); must be set while mat.has_sediment_metamorphism is on.")
        ("mat.mattype_extrusive", opt::value<int>(&p.mat.mattype_extrusive)->default_value(-1),
         "Material of the extruded surface deposit (bc.surface_extrusion); -1 = mattype_sediment. "
         "With fluid_source.melting_law = katz and mat.rock_melt_depletion its markers carry "
         "mat.rock_melt_solid_depletion, as consolidated melt does; otherwise D = 0.\n")
        ("mat.extrusion_spread", opt::value<double>(&p.mat.extrusion_spread)->default_value(0.0),
         "Lateral spreading of the extruded deposit (bc.surface_extrusion): the "
         "fraction in [0, 1] of the deposit increment smoothed over the surface facet graph per "
         "sweep; 0 (default) = the deposit stays where it erupted. Conservative and "
         "positivity-preserving, so no dt limit. Above ~0.5 most of the increment spreads in one "
         "sweep; use mat.extrusion_spread_sweeps for more.\n")
        ("mat.extrusion_spread_sweeps", opt::value<int>(&p.mat.extrusion_spread_sweeps)->default_value(1),
         "Number of mat.extrusion_spread sweeps per step (>= 1): n sweeps of fraction a reach "
         "~sqrt(a*n/2) facets, and equal a*n give the same profile to leading order. The reach "
         "is fixed in elements, not metres: a regularizer that does not converge under "
         "refinement.\n")
        ("mat.extrusion_temperature", opt::value<double>(&p.mat.extrusion_temperature)->default_value(-1.0),
         "Temperature [K] of the extruded deposit (bc.surface_extrusion); negative "
         "(default) = the receiving element's temperature, so no sensible heat. Set the magmatic "
         "temperature to inject it.\n")
        ("mat.extrusion_latent_heat", opt::value<double>(&p.mat.extrusion_latent_heat)->default_value(0.0),
         "Latent heat [J/kg] released as the erupted melt crystallises "
         "(bc.surface_extrusion); 0 (default) = off. "
         "One-sided: the erupted melt's enthalpy is never removed as it "
         "leaves, so this adds heat. Ledger: .compaction heat_extruded [J].\n")
        ("mat.mattype_sediment", opt::value<int>(&p.mat.mattype_sediment)->default_value(0),
         "Index of sediment material. Should be the same as mattype['sediment'] in 2vtk.py for sediment time convertion. "
         "With mat.phase_change_option 3: wet crust for the serpentinization grid (with mat.has_serpentinization) "
         "and the source of the sediment chain (with mat.has_sediment_metamorphism); with either it must be "
         "set in the cfg.")
        ("mat.mattype_mor_extrusion", opt::value<int>(&p.mat.mattype_mor_extrusion)->default_value(0),
         "Index of mid-ocean-ridge extrusion material. Unused: no phase change reads it.")
        ("mat.mattype_asthenosphere", opt::value<int>(&p.mat.mattype_asthenosphere)->default_value(0),
         "Index of asthenosphere.")
        ("mat.max_viscosity", opt::value<double>(&p.mat.visc_max)->default_value(1e24),
         "Max. value of viscosity (in Pa.s); not below mat.min_viscosity")
        ("mat.min_viscosity", opt::value<double>(&p.mat.visc_min)->default_value(1e18),
         "Min. value of viscosity (in Pa.s); not above mat.max_viscosity")
        ("mat.visc_cut", opt::value<double>(&p.mat.visc_cut)->default_value(0),
         "Viscosity [Pa s] under which the Maxwell update and dt_maxwell use the shear "
         "modulus G*viscosity/visc_cut. With visc_cut >= mat.min_viscosity, "
         "dt*G_eff/(2*viscosity) stays <= 0.25 below mat.min_viscosity too (melt weakening, "
         "control.compaction_weakened_viscosity_floor); with a smaller visc_cut it is 0.25*min_viscosity/visc_cut there. 0 = off.\n"
         "Migration (DEV, 2026-12-15): the branch applied it at 1e15 in every run; master has no cut. "
         "Set 1e15 to keep that behaviour.")
        ("mat.max_tension", opt::value<double>(&p.mat.tension_max)->default_value(1e9),
         "Max. value of tensile stress (in Pa)")
        ("mat.max_thermal_diffusivity", opt::value<double>(&p.mat.therm_diff_max)->default_value(5e-6),
         "Max. value of thermal diffusivity (in m^2/s)")
        ("mat.convert_rate_oceanic_crust", opt::value<double>(&p.mat.convert_rate_oceanic_crust)->default_value(1.e-13),
         "Converting rate from melting to oceanic crust. Unused: no phase change reads it.")
        ("mat.serpentinization_thickness", opt::value<double>(&p.mat.serpentinization_thickness)->default_value(10e3),
         "Thickness (in m) of the mantle layer above wet crust (oceanic crust, sediment or sedimentary rock) that turns into serpentinite "
         "(mat.phase_change_option is 3 with mat.has_serpentinization). Counted in whole background-grid "
         "cells below the marker's own "
         "cell (cell size mesh.resolution * mesh.vt_size), down to a wet-crust-dominant cell "
         "(mat.wet_crust_fraction_threshold), so the effective "
         "reach differs from it by up to two cells, and the thickness must be positive and at least one cell. "
         "Default 10e3: heuristic, untuned.")
        ("mat.serpentinization_wet_crust_margin", opt::value<double>(&p.mat.serpentinization_wet_crust_margin)->default_value(-1.0),
         "Horizontal margin (in m) for the serpentinization wet-crust-below test. When >= 0, a wet-crust-dominant "
         "grid cell triggers conversion only if the marker's horizontal position lies within the cell's "
         "wet-crust extent (recorded per cell at grid build) widened by this margin -- suppressing the "
         "column-quantization false positive at a slab bend, where a cell is wet-crust-dominant from wet crust "
         "up to a whole cell size away horizontally. < 0 (default) disables: whole-column behavior.")
        ("mat.serpentinization_max_depth", opt::value<double>(&p.mat.serpentinization_max_depth)->default_value(150e3),
         "mat.phase_change_option 3 with mat.has_serpentinization: no mantle deeper than this (in m below the "
         "local free surface) serpentinizes. It also ends the serpentinization grid, at this depth plus "
         "mat.serpentinization_thickness and one cell. Must be positive. Default 150e3, heuristic, untuned: slab "
         "dehydration, the water source, is essentially complete by ~150 km, shallower than the antigorite "
         "stability field's cold-slab extrapolation (> 200 km at 500 C).")
        ("mat.wet_crust_fraction_threshold", opt::value<double>(&p.mat.wet_crust_fraction_threshold)->default_value(0.5),
         "mat.phase_change_option 3 with mat.has_serpentinization: a serpentinization grid cell is wet-crust-dominant, "
         "so it can serpentinize the mantle above it, when more than this fraction of its markers is wet crust. "
         "In [0, 1). A cell holds markers.markers_per_element times (cell / element measure) markers, nominally "
         "~2.3 in 2D and ~4.2 in 3D at mesh.vt_size 0.5, so at 0.5 a two-marker cell needs both. Default 0.5, "
         "untuned: geoflac's 0.8 (of an element, with no source) leaves out the cell that straddles the slab top "
         "and cuts the serpentinite band of examples/subduction.cfg by more than half.")
        ("mat.has_serpentinization", opt::value<bool>(&p.mat.has_serpentinization)->default_value(true),
         "mat.phase_change_option 3: enable mantle<->serpentinite (mantle above the slab serpentinizes inside the "
         "antigorite stability field; serpentinite above 550 C outside it dehydrates back to mantle). Default on. "
         "Needs mattype_serpentinite and mattype_oceanic_crust, and mattype_sediment set in the cfg. "
         "Off: no serpentinization grid is built, and the checks on its inputs are skipped: mattype_mantle, "
         "mattype_serpentinite and the wet-crust materials distinct, mattype_serpentinite in range and set, "
         "mattype_sediment set, serpentinization_thickness positive and at least one grid cell, mesh.vt_size positive. "
         "mattype_mantle and mattype_sediment stay range-checked with the other base material "
         "indices, and the rule "
         "checks still run (see the other has_* switches); every key an active rule reads must be set in "
         "the cfg.")
        ("mat.has_eclogitization", opt::value<bool>(&p.mat.has_eclogitization)->default_value(true),
         "mat.phase_change_option 3: enable oceanic crust->eclogite (Hacker 2003). Default on. Needs "
         "mattype_oceanic_crust and mattype_eclogite set, distinct, and not mattype_mantle, and "
         "mattype_sediment different from mattype_oceanic_crust (deposits would turn into eclogite). "
         "Like every has_* switch, no two active rules may start from one material.")
        ("mat.has_hydrous_mantle_dehydration", opt::value<bool>(&p.mat.has_hydrous_mantle_dehydration)->default_value(false),
         "mat.phase_change_option 3: enable hydrous (chlorite) mantle->mantle dehydration (Grove 2009). "
         "Default off. Needs mattype_hydrous_mantle.")
        ("mat.has_sediment_metamorphism", opt::value<bool>(&p.mat.has_sediment_metamorphism)->default_value(false),
         "mat.phase_change_option 3: enable the sediment chain sediment->sedimentary rock->metasediment->schist "
         "(compaction uses geoflac's unsourced thresholds, the next step Montanez & Crossey 2017, the last "
         "Wei 2004). Default off. "
         "Needs mattype_sediment_rock / mattype_metasediment / mattype_schist.")

        // these parameters need to parsed later
        ("mat.rho0", opt::list()->default_value("[3210]"),
         "Material density at 0 Pa and 273 K '[d0, d1, d2, ...]' (kg/m^3). "
         "With hydraulics enabled this is the solid grain density used in the saturated mixture.")
        ("mat.alpha", opt::list()->default_value("[3e-5]"),
         "Volumetic thermal expansion of the materials '[d0, d1, d2, ...]' (in 1/Kelvin)")

        ("mat.bulk_modulus", opt::list()->default_value("[128.2e9]"),
         "Bulk modulus of the materials '[d0, d1, d2, ...]' (in Pa)")
        ("mat.shear_modulus", opt::list()->default_value("[80.5e9]"),
         "Shear modulus of the materials '[d0, d1, d2, ...]' (in Pa)")

        ("mat.visc_exponent", opt::list()->default_value("[3.05]"),
         "Exponents of non-linear viscosity of the materials'[d0, d1, d2, ...]'")
        ("mat.visc_coefficient", opt::list()->default_value("[1.25e-1]"),
         "Pre-exponent coefficient of non-linear viscosity of the materials '[d0, d1, d2, ...]'")
        ("mat.visc_activation_energy", opt::list()->default_value("[3.76e5]"),
         "Activation energy of non-linear viscosity of the materials '[d0, d1, d2, ...]' (in J/mol)")
        ("mat.visc_activation_volume", opt::list()->default_value("[0.e-6]"),
         "Activation volume of non-linear viscosity of the materials '[d0, d1, d2, ...]' (in m^3/mol). "
         "The creep law uses E + P*V, with P the pressure of the element, positive in compression.")

        ("mat.heat_capacity", opt::list()->default_value("[1e3]"),
         "Heat capacity (isobaric) of the materials '[d0, d1, d2, ...]' (in J/kg/Kelvin)")
        ("mat.therm_cond", opt::list()->default_value("[3]"),
         "Thermal conductivity of the materials '[d0, d1, d2, ...]' (in W/m/Kelvin)")
        ("mat.radiogenic_heat_prod", opt::list()->default_value("[0]"),
         "Radiogenic heat production rate of the materials '[d0, d1, d2, ...]' (in W/kg). "
         "Used to initialize radiogenic heating and to prescribe heating for mesh.remesh_bottom_material.")

        ("mat.pls0", opt::list()->default_value("[0]"),
         "Plastic strain of the materials where weakening starts '[d0, d1, d2, ...]' (no unit)")
        ("mat.pls1", opt::list()->default_value("[0.1]"),
         "Plastic strain of the materials where weakening saturates '[d0, d1, d2, ...]' (no unit)")
        ("mat.cohesion0", opt::list()->default_value("[4e7]"),
         "Cohesion of the materials when weakening starts '[d0, d1, d2, ...]' (in Pa)")
        ("mat.cohesion1", opt::list()->default_value("[4e6]"),
         "Cohesion of the materials when weakening saturates '[d0, d1, d2, ...]' (in Pa)")
        ("mat.friction_angle0", opt::list()->default_value("[30]"),
         "Friction angle of the materials when weakening starts '[d0, d1, d2, ...]' (in degree)")
        ("mat.friction_angle1", opt::list()->default_value("[5]"),
         "Friction angle of the materials when weakening saturates '[d0, d1, d2, ...]' (in degree)")
        ("mat.dilation_angle0", opt::list()->default_value("[0]"),
         "Dilation angle at the start of weakening (degrees). With evolving porosity "
         "negative angles weaken towards zero as pores close.")
        ("mat.dilation_angle1", opt::list()->default_value("[0]"),
         "Dilation angle after weakening (degrees). For evolving pores, nonnegative softening "
         "sets the opening capacity. Compaction can restore the ability to dilate.")
        ("mat.critical_porosity", opt::list(),
         "Alias for mat.critical_state_porosity.")
        ("mat.critical_state_porosity", opt::list()->default_value("[0]"),
         "Porosity at which shear dilation stops. Zero estimates it from the positive dilation "
         "angles and pls0, pls1. A measured value overrides that estimate per material. "
         "Requires plasticity with evolving porosity.")
        ("mat.duvaut_lions_time", opt::list()->default_value("[0]"),
         "Duvaut-Lions relaxation time tau of the materials '[d0, d1, d2, ...]' (in seconds), used by "
         "the *-duvautlions rheology types. Each step the stress becomes (1-w)*elastic trial + "
         "w*rate-independent return, and the plastic-strain increment is scaled by w, with "
         "w = dt/(tau+dt); tau = 0 is the rate-independent return, bit for bit. The initial "
         "equilibrium solve keeps the rate-independent return, and with control.has_shear_heating "
         "the heat includes the work of the overstress.\n"
         "tau is a numerical regularization: the overstress relaxes over tau and gives a softening "
         "shear band a width W set by tau and the loading rate, which reduces its dependence on "
         "the element size. Bands narrower than about 3 elements across W still follow the mesh. "
         "To choose tau and the mesh: (1) pick a target width W and set tau ~ W*dc/(2.3*G*V), with "
         "dc the strength lost by softening (cohesion0 - cohesion1), G the shear modulus and V the "
         "fault slip rate; the prefactor 2.3 was measured on examples/core-complex-dl.cfg "
         "(tau = 3.3e8 s and V ~ 2e-9 m/s give W ~ 1.15 km), so treat the formula as a scaling. "
         "(2) Give elements of about W/5 to every place where a fault may start: a refined zone "
         "(mesh.meshing_option 2) around the initial weak zone, so the band forms on fine elements "
         "from t = 0, plus MMG plastic-strain refinement (mesh.mmg_metric_refine_coeff, e.g. 100) "
         "to follow faults as they grow; refinement alone acts too late, since it needs plastic "
         "strain first. (3) Stop the refinement at about W/5: its floor is sqrt(mesh.smallest_size) * "
         "mesh.mmg_remesh_defensive_tiny_ratio * mesh.resolution. On that example, fixed 250 m and "
         "167 m meshes give main-fault widths within 3 % (1.38 and 1.35 km at 40-50 kyr), and the "
         "example, with its W/5 floor, a band 10 % wider (1.48 km); on finer fixed meshes "
         "(measured before the port onto master) the band was still narrowing slowly. A larger "
         "tau costs overstress "
         "(12-19 MPa on that example).")

        ("mat.reference_porosity", opt::list()->default_value("[]"),
         "Measurement porosity for bulk_modulus, shear_modulus, biot_coeff and hydraulic_perm. "
         "Defaults to the initial porosity. A different initial state requires a positive reference "
         "and finite grain modulus. Finite-density flow updates calibrated isotropic moduli and "
         "Biot coupling with storage porosity (output field 'porosity') using spherical modified DEM.")
        ("mat.permeability_reference_porosity", opt::list()->default_value("[]"),
         "Legacy permeability-only measurement porosity. Cannot be combined with mat.reference_porosity. "
         "Compaction flow requires it: one value above mat.percolation_threshold, at which "
         "mat.hydraulic_perm is the permeability.")
        ("mat.pore_recovery_time", opt::list()->default_value("[0]"),
         "Recovery time in seconds at pore_recovery_temperature; 0 disables recovery. "
         "Recovery acts on the Biot porosity change from plastic volumetric strain. "
         "The extra pore content proportional to failure_pressure_coeff minus biot_coeff persists. "
         "Requires porosity_evolution_option=1.")
        ("mat.pore_recovery_temperature", opt::list()->default_value("[293]"),
         "Reference absolute temperature for pore recovery (K).")
        ("mat.pore_recovery_energy", opt::list()->default_value("[0]"),
         "Nonnegative activation energy for pore recovery (J/mol); tau=tau0*(T/T0)*exp(E/R*(1/T-1/T0)).")
        ("mat.porosity", opt::list()->default_value("[0.0]"),
         "Legacy alias for ic.porosity_by_mattype.")
        ("mat.permeability_evolution_option", opt::value<int>(&p.mat.permeability_evolution_option)->default_value(0),
         "Permeability: 0 fixed, 1 Kozeny-Carman, 2 power law, 3 the compaction flow "
         "law k = hydraulic_perm*((phi - percolation_threshold)/(permeability_reference_porosity - "
         "percolation_threshold))^permeability_exponent, 0 at or below the threshold. "
         "Models 1 and 2 require evolving porosity (control.porosity_evolution_option 1 or 2) and use "
         "the porosity field under option 1 and structural porosity under option 2; model 3 "
         "is the law of porosity option 3 (compaction-flow melt transport), which requires it.")
        ("mat.permeability_exponent", opt::list()->default_value("[3]"),
         "Positive dimensionless exponent n in k=k_ref*(phi/phi_ref)^n for permeability_evolution_option=2, "
         "and of the compaction-flow law (option 3). "
         "Evaluate each material at the transport porosity before taking the harmonic mean.")
        ("mat.hydraulic_perm", opt::list()->default_value("[1e-14]"),
         "Isotropic intrinsic permeability at the reference porosity (m^2); under compaction flow, at mat.permeability_reference_porosity. Mixed elements use the harmonic mean over their markers.")
        ("mat.percolation_threshold", opt::list()->default_value("[0]"),
         "Compaction-flow percolation threshold phi_c, below which melt is immobile: k = 0 at or below it "
         "(mat.permeability_evolution_option 3); an element at or below phi_c may only gain melt "
         "(control.compaction_facet_gate, or the routed clip); and the yield shift sigma' = sigma + "
         "failure_pressure_coeff*pf is skipped there (Keller 2013 x_phi). Default 0 = none. The solitary-wave seeder and "
         "magmon-speed law assume no threshold; ic.porosity_blob_background <= phi_c makes the "
         "background immobile.")
        ("mat.dual_porosity_storage", opt::list()->default_value("[0]"),
         "Immobile matrix reservoir storage per bulk volume in 1/Pa.")
        ("mat.dual_porosity_exchange", opt::list()->default_value("[0]"),
         "Explicit exchange coefficient between transport and matrix pressure in 1/(Pa s).")
        ("mat.fluid_rho0", opt::list()->default_value("[1000]"),
         "Reference fluid density for Darcy gravity and saturated mixture weight '[d0, d1, d2, ...]' (kg/m^3)")
        ("mat.fluid_heat_capacity", opt::list()->default_value("[4180]"),
         "Fluid heat capacity '[d0, d1, ...]' in J/kg/K, for groundwater heat transport.")
        ("mat.fluid_alpha", opt::list()->default_value("[2.07e-4]"),
         "Thermal expansivity of the fluids at 0 Pa and 293 K '[d0, d1, d2, ...]' (in K^-1)")
        ("mat.fluid_bulk_modulus", opt::list()->default_value("[2.17e9]"),
         "Bulk modulus of the fluids at 0 Pa and 293 K '[d0, d1, d2, ...]' (in Pa)")
        ("mat.fluid_visc", opt::list()->default_value("[1.002e-3]"),
         "Dynamic viscosity of the fluids at 0 Pa and 293 K '[d0, d1, d2, ...]' (in Pa s).")
        ("mat.biot_coeff", opt::list()->default_value("[1.0]"),
         "Biot-Willis coefficient '[d0, d1, ...]'. Optional alternative to specifying bulk_modulus_s.")
        ("mat.failure_pressure_coeff", opt::list()->default_value("[1.0]"),
         "Dimensionless pore-pressure coefficient for yield '[d0, d1, ...]'. One gives Terzaghi effective stress. "
         "With saturated poroelastic feedback it also weights the plastic volume change in the fluid content and shear work.")
        ("mat.bulk_modulus_s", opt::list(),
         "Bulk modulus of the solid grains '[d0, d1, ...]' (Pa). Omit both this and biot_coeff for incompressible grains.")
        ("mat.pore_saturation_option", opt::list()->default_value("[0]"),
         "Pore saturation law of the materials '[m0, m1, ...]', with suction s = -p "
         "and relative permeability kr: 0 saturated; 1 van Genuchten-Mualem, "
         "Se = (1 + (alpha*s)^n)^(-m), m = 1 - 1/n, kr = Se^(1/2)*(1 - (1 - Se^(1/m))^m)^2; "
         "2 Brooks-Corey-Burdine, Se = (alpha*s)^(-n) above the air-entry suction 1/alpha, "
         "kr = Se^(3 + 2/n); 3 Gardner, Se = kr = exp(-alpha*s), one alpha for both. "
         "Saturation S = Sr + (1 - Sr)*Se. A phase change must join materials that hold "
         "the same saturation at the pressure where it occurs.")
        ("mat.pore_saturation_alpha", opt::list()->default_value("[1e-4]"),
         "Pore saturation alpha of the materials '[d0, d1, ...]' (1/Pa). An alpha per metre "
         "of pressure head converts as alpha/(rho_f*g).")
        ("mat.pore_saturation_n", opt::list()->default_value("[2]"),
         "Pore saturation exponent '[d0, d1, ...]': van Genuchten n > 1, "
         "or the Brooks-Corey pore-size index > 0. Unused by Gardner.")
        ("mat.pore_saturation_residual", opt::list()->default_value("[0]"),
         "Residual saturation of the materials '[d0, d1, ...]', 0 <= Sr < 1.")
        ("mat.pore_saturation_storage_option", opt::value<int>(&p.mat.pore_saturation_storage_option)->default_value(0),
         "Fluid storage of partly saturated pores with fluid_mass_option=0: 0 keeps the saturated phi0/K_f at every saturation; "
         "1 (experimental) weights it by the saturation S, so the content is "
         "(alpha - phi0)/K_s*p + phi*S + phi0/K_f*S*p plus the fixed-stress terms. Option 1 needs "
         "(alpha - phi)/K_s + phi*Sr/K_f > 0 for each unsaturated material, and its hydraulic step "
         "shrinks by the smallest ratio of that storage, with the fixed-stress term, to the saturated one.")

        ("mat.n_melt", opt::value<double>(&p.mat.n_melt)->default_value(1.0),
         "Melt-fraction exponent in the mush relation. "
         "n=1 -> closed-form solution (only value currently implemented). Default 1.\n")
        ("mat.porosity_weakening", opt::value<double>(&p.mat.porosity_weakening)->default_value(25.0),
         "Two-regime rheology (PDF Sec.4): melt-weakening coefficient alpha_phi in the framework "
         "branch eta = eta_s*exp(-alpha_phi*phi), from olivine-basalt creep (Mei et al. 2002, "
         "EPSL 201), calibrated on 0.02 <= phi <= 0.12. Range 20-40. Default "
         "25.\n")

        // Compaction flow (McKenzie compaction) flow material parameters (control.porosity_evolution_option = 3)
        ("mat.cavitation", opt::value<bool>(&p.mat.cavitation)->default_value(true),
         "Compaction-flow cavitation floor: pf cannot fall below mat.fluid_pressure_floor (the vapour "
         "pressure); the unfilled pore volume is booked as vapour porosity ('vapour porosity', "
         ".compaction lim_cavit / st_vap_total) and must close before pf rises. Without it a sealed "
         "dilating element reaches pf = -1/(phi*beta_f) x strain (Neuzil & Pollock 1983; real "
         "fluids vaporise near 0, Brantut 2020). Default yes; left at the default it is off for "
         "gravity-free runs, control.compaction_pair_fs_form and runs without compaction flow.\n")
        ("mat.fluid_pressure_floor", opt::value<double>(&p.mat.fluid_pressure_floor)->default_value(0.0),
         "Cavitation floor [Pa] for mat.cavitation: the fluid vapour pressure (0 for silicate "
         "melt; ~2e3 for water at 20 C).\n")
        ("mat.damage_strain_scale", opt::value<double>(&p.mat.damage_strain_scale)->default_value(0.0),
         "Plastic-damage permeability (doc/dev/compaction-flow-transport.md): strain scale eps_D "
         "of a healing damage D in [0, 1], D <- 1 - (1 - D exp(-dt/tau_h)) "
         "exp(-delta_plstrain/eps_D) per step. For transport only (permeability, gate, CFL, "
         "delta_c) D lowers phi_c to phi_c - (phi_c - percolation_threshold_damaged) D. Requires "
         "percolation_threshold > 0 and a plastic rheology. Saved as 'damage' (a frame without "
         "it restarts at D = 0). Default 0 = off.\n")
        ("mat.damage_heal_time_in_yr", opt::value<double>(&p.mat.damage_heal_time_in_yr)->default_value(1e4),
         "Healing time tau_h [yr] of mat.damage_strain_scale: D decays as exp(-t/tau_h) while the "
         "element does not yield.\n")
        ("mat.percolation_threshold_damaged", opt::value<double>(&p.mat.percolation_threshold_damaged)->default_value(1e-3),
         "Percolation threshold at full damage (D = 1) for mat.damage_strain_scale. 1e-3 is the volume "
         "fraction at which dilatant crack porosity percolates in salt (Peach & Spiers 1996); 0 "
         "removes the threshold outright (Li et al. 2023). Must be in [0, percolation_threshold).\n")
        ("mat.compaction_viscosity_ratio", opt::value<double>(&p.mat.compaction_viscosity_ratio)->default_value(1e3),
         "Compaction-flow bulk/shear viscosity ratio: zeta = r_zeta*eta*phi^-m_visc. The default 1e3 "
         "is a numerical choice; Y&P 2015 Eq. 24 gives 2m/(m+1) in {1, 4/3}, and most validated "
         "cfgs use 1. delta_c ~ sqrt(zeta), so the default gives a ~30x larger compaction "
         "length.\n")
        ("mat.compaction_viscosity_exponent", opt::value<double>(&p.mat.compaction_viscosity_exponent)->default_value(0.0),
         "Compaction-flow compaction-viscosity porosity exponent m in zeta = r_zeta*eta*phi^-m_visc.\n")
        ("mat.porosity_min", opt::value<double>(&p.mat.porosity_min)->default_value(0.0),
         "Compaction-flow porosity lower clamp on melt transport. Above 0 it is not a positivity guard: "
         "the clamp and its div(q) clip can create melt at the floor (.compaction led_clip, "
         "led_clamped). DEV(open, 2026-08-09): the clip ledger is null on c1c2-smoke; "
         "chimney-class runs are unchecked (doc/dev/compaction-flow.md, phi-min-clip). "
         "Freezing under fluid_source.melting_law "
         "may take phi below it, to fluid_source.melt_porosity_floor; the pair and undrained storage then "
         "keep this floor's phi*beta_f. Default 0, but compaction_yp_pair and compaction_undrained stop the "
         "run if it is left at the default: set a positive floor, or write 0.0 explicitly to "
         "accept the NaN hazard.\n")
        ("mat.porosity_max", opt::value<double>(&p.mat.porosity_max)->default_value(1.0),
         "Compaction-flow porosity upper clamp on melt TRANSPORT in the porosity-evolution update. Melting "
         "under fluid_source.melting_law may take phi above it, toward the law's equilibrium, up to "
         "fluid_source.melt_porosity_ceiling. Default 1.\n")
        ("control.compaction_fixed_stress", opt::value<double>(&p.control.compaction_fixed_stress)->default_value(0.0),
         "Fixed-stress split coupling of pf to the solid stress "
         "(doc/dev/compaction-flow-yp-pair.md): c > 0 adds c*alpha^2/K to the pf "
         "storage and the rate coupling dpf = (alpha/(K*S_eff))*(P_s - ps_old) once per step, "
         "never the trace level: the contractive fixed-stress scheme (Kim et al. 2011; "
         "Mikelic-Wheeler 2013) for c >= 0.5, so c must be 0 or >= 0.5; c = 1 recommended. "
         "Default 0 (off). Excludes "
         "compaction_yp_pair and compaction_undrained.\n")
        ("control.compaction_pair_fs_form", opt::value<bool>(&p.control.compaction_pair_fs_form)->default_value(false),
         "The pair's fluid row in its fixed-stress identity form: the same physics at sweep "
         "convergence, with the divq denominator S_pair + (1+r_b/g)/K, which relaxes the pf "
         "diffusion CFL by ~1 + 1/(K*S_pair). It contracts by ~1/(1+K*S_pair) per sweep, so size "
         "compaction_pt_sweeps to that (3 leave it unconverged). Requires compaction_yp_pair; excludes "
         "mat.cavitation, compaction_pressure_solver = anderson and compaction_pressure_jump_rate. Default no.\n")
        ("mat.has_bulk_yield", opt::value<bool>(&p.mat.has_bulk_yield)->default_value(false),
         "Bulk yield / viscoplastic compaction cap on the Y&P pair (Keller, May & Kaus 2013, "
         "Eqs. 37-43; doc/dev/compaction-flow-yp-pair.md), Bingham-overstress backward "
         "Euler: when the pair's trial P_e leaves [tau_II - sigma_T, Y_c], only the excess over "
         "the yield stress P_y drives the volumetric flow and the conjugate fluid exchange "
         "(P_e = (X + r_b*P_y)/(1+r_b), dP_f += s_c*(P_e - P_y); equilibrium P_e -> P_y on the "
         "physical tau_b). sigma_T = the element tensile strength ten_max from plastic_props "
         "(the SAME threshold as tensile plastic yield); Y_c = pore_collapse_yield. The tensile "
         "branch is Keller's dyking criterion = the mass-consistent hydrofracture; it supersedes "
         "the legacy pf cap on pair elements. Requires compaction_yp_pair and rheology_type = "
         "elasto-visco-plastic. Default false (off, bit-exact).\n")
        ("mat.pore_collapse_yield", opt::value<double>(&p.mat.pore_collapse_yield)->default_value(0.0),
         "Compression-side bulk yield Y_c [Pa] (pore-collapse cap) for has_bulk_yield: P_e above "
         "Y_c is clipped and routed to plastic compaction (porosity destroyed). 0 (default) = no "
         "compression cap (tensile/dyking branch only).\n")
        ("mat.frame_yield", opt::list()->default_value("[0]"),
         "Per-material frame compaction yield Y_frame [Pa] '[y0, y1, ...]' "
         "(doc/dev/compaction-flow-yp-pair.md; Perzyna cap after Jacquey & Cacace 2020 part II): "
         "the pair's compaction and fluid exchange act only on <P_e - Y_frame>, so an element "
         "below Y_frame is poroelastic and its frame holds the load; above it P_e relaxes toward "
         "Y_frame. has_bulk_yield's tensile branch overrides the hold. 0 (default) = McKenzie "
         "rest P_e -> 0 (hot mantle); above the drained (1-phi)*(P_lith - pf_hyd) a cold crust "
         "stays drained. Requires compaction_yp_pair; a pore_collapse_yield > 0 must be >= max Y_frame.\n")
        ("mat.decompaction_weakening", opt::value<double>(&p.mat.decompaction_weakening)->default_value(1.0),
         "Decompaction weakening factor R (Rass et al. 2019 Eq. 8; "
         "doc/dev/compaction-flow-yp-pair.md): the pair's compaction viscosity drops by 1/R where "
         "the matrix decompacts, zeta_eff = zeta*[1 + (1/2)(1/R-1)(1 + tanh(-P_e/lam))], solved "
         "per element inside every sweep. Channels live on delta_c/sqrt(R): keep >= 8 elements "
         "per local delta_c (watch res_dc_h_min in the .compaction log). Requires compaction_yp_pair and "
         "compaction_dphi_frac > 0. 1 (default) = off.\n")
        ("mat.decompaction_weakening_width", opt::value<double>(&p.mat.decompaction_weakening_width)->default_value(0.03),
         "Regularization width of the zeta_eff sigmoid as a FRACTION of p* = "
         "(rho_s - rho_f)*g*delta_c (Rass reference 0.01; use >= ~0.03 at marginal resolution). "
         "The smooth tanh switch IS the regularization -- never a Heaviside. Default 0.03.\n")
        ("mat.dilatancy_porosity_coeff", opt::value<double>(&p.mat.dilatancy_porosity_coeff)->default_value(0.0),
         "Plastic dilatancy porosity source D (Hegyi et al. 2026 Eq. 4; Stage C3 of "
         "doc/dev/compaction-flow-yp-pair.md): shear-yielding elements create pore space at "
         "dphi/dt = 2*D_eff*(delta_plstrain/dt)*(1-phi), D_eff = D*max(0, 1 - phi/"
         "dilatancy_porosity_limit), budget-attributed (melt_plastic). In pair mode the v4 "
         "derivation applies: the in-pair suction cancels against the conjugate exchange and "
         "only the ambient-overpressure supply gate survives (parameters.hpp v4 note); "
         "non-pair keeps the v2 relaxation-factored suction. Typical D ~ 0.01. Requires "
         "compaction flow + a plastic rheology. 0 (default) = off, bit-exact.\n"
         "CALIBRATION vs the Mohr-Coulomb dilation angle: with "
         "an MC frame D ~ sin(psi) to leading order; exactly D = [sin(psi)/(1-sin(psi))] "
         "divided by the depls invariant sqrt((3+2*anpsi+3*anpsi^2)/8), anpsi = "
         "(1+sin psi)/(1-sin psi). So the validated D = 1e-3 corresponds to psi ~ 0.06 deg, "
         "and a geological psi = 10-35 deg maps to D = 0.17-0.53 -- above this parameter's "
         "[0, 0.1] ceiling and 17-53x past the D_cr ~ 0.012 detonation line. D and "
         "mat.dilation_angle0/1 are NOT one degree of freedom (anpsi also scales the plastic "
         "multiplier; D is a pure supply-gated mass source), so setting BOTH is rejected at "
         "input time as a double-count.\n")
        ("mat.dilatancy_porosity_limit", opt::value<double>(&p.mat.dilatancy_porosity_limit)->default_value(0.30),
         "Critical-state / disaggregation porosity ending the dilatancy ramp (Keller range "
         "0.25-0.35). Default 0.30.\n")
        ("mat.rock_melt_freeze_dT", opt::value<double>(&p.mat.rock_melt_freeze_dT)->default_value(0.0),
         "fluid_source.melting_law = katz: the melt's own solidus, an offset [K] below the dry Katz "
         "(2003) eq. 4 solidus Ts(P): consolidation needs F = 0 and T < Ts - dT (with water, "
         "min(Tws, Ts - dT)), so melt between the two passes and can intrude colder crust. A dry "
         "tholeiite lies within ~50 K of Ts (Yoder & Tilley 1962); a few wt% water lowers it by "
         "> 250 K. Must be >= 0. Default 0.\n")
        ("mat.rock_melt_water_wt", opt::value<double>(&p.mat.rock_melt_water_wt)->default_value(0.0),
         "fluid_source.melting_law = katz: bulk water content X_H2O [wt%] of the fertile rock (Katz 2003 "
         "eqs. 15-18 solidus depression, D_H2O = 0.01). 0 (default) = anhydrous.\n")
        ("mat.rock_melt_cpx_modal", opt::value<double>(&p.mat.rock_melt_cpx_modal)->default_value(0.15),
         "fluid_source.melting_law = katz: modal clinopyroxene M_cpx of the fertile rock (Katz 2003 "
         "eqs. 6-7; sets the cpx-out kink). Default 0.15 (Katz).\n")
        ("mat.rock_melt_depletion", opt::value<bool>(&p.mat.rock_melt_depletion)->default_value(true),
         "fluid_source.melting_law = katz: markers carry their depletion D (melt produced from their "
         "rock, as a mass fraction; < 0 = enriched). Only melt that has left the element counts: "
         "D_x = max(D - m_e, 0), m_e the present melt; equilibria (F - D_x)/(1 - D_x) for a "
         "residue, F*(1 - D) for enriched rock. Arriving melt is booked as local. Frames write "
         "markerset.fmelt and 'rock melt depletion'. no = every marker stays fertile. Default "
         "yes.\n")
        ("mat.mattype_solidified_melt", opt::value<int>(&p.mat.mattype_solidified_melt)->default_value(-1),
         "fluid_source.melting_law = katz: material of the markers made where melt consolidates: "
         "every full marker share of solidified volume becomes a marker of this type (genesis 5) "
         "carrying rock_melt_solid_depletion. -1 (default) = none: the melt refreezes into the "
         "residue (D decreases). Requires rock_melt_depletion.\n")
        ("mat.rock_melt_solid_depletion", opt::value<double>(&p.mat.rock_melt_solid_depletion)->default_value(-1.0),
         "fluid_source.melting_law = katz: depletion D of a solidified-melt marker (and the floor "
         "when melt refreezes into the residue), also given to the extruded deposit's markers. "
         "Must be < 1. Negative = enriched: equilibrium F*(1 - D), (1 - D)x the peridotite "
         "productivity above its solidus (default -1: 2x; a basalt is ~20x in its 1100-1200 C "
         "window). D > 0 melts on (F - D)/(1 - D).\n")
        ("mat.fluid_conductivity", opt::value<double>(&p.mat.fluid_conductivity)->default_value(1.5),
         "Fluid (melt) thermal conductivity [W/m/K] for the mixture k of the melt-borne heat transport. "
         "Default 1.5 (basaltic melt); liquid water 0.56.\n")
        ("control.compaction_undrained", opt::value<bool>(&p.control.compaction_undrained)->default_value(false),
         "Undrained split of the compaction-flow coupling (the explicit-FLAC architecture): pf "
         "co-updates with the volumetric strain once per step (dpf = -M*edvoldt*dt, M = 1/S_f) "
         "and the pseudo-mass uses the undrained modulus K_u = K + M, keeping the explicit "
         "mechanics CFL-stable (Kim et al. 2011; FLAC's apparent-modulus rule). A porosity_min "
         "left at its default stops the run (M diverges as phi -> 0). Excludes compaction_fixed_stress "
         "and compaction_yp_pair. Default false.\n")

        ("mat.visc_fixed", opt::list()->default_value("[0]"),
         "Fixed viscosity for each material (Pa·s). Use 0 to use the normal rheology calculation.")
        // for rate-and-state friction
        ("mat.direct_a", opt::list()->default_value("[0.020]"),
         "rate-and-state friction parameter a '[d0, d1, d2, ...]' (-)")
        ("mat.evolution_b", opt::list()->default_value("[0.025]"),
         "rate-and-state friction parameter b '[d0, d1, d2, ...]' (-)")
        ("mat.characteristic_velocity", opt::list()->default_value("[1e-6]"),
         "rate-and-state friction parameter V0 '[d0, d1, d2, ...]' (-)")
        ("mat.characteristic_distance", opt::list()->default_value("[4e-3]"),
         "rate-and-state friction parameter Dc '[d0, d1, d2, ...]' (-)")
        ("mat.state_var_model", opt::value<int>(&p.mat.state_var_model)->default_value(0),
         "State variable evolution model for rate-and-state friction.\n"
         "0: steady-state friction (no state evolution),\n"
         "1: aging law,\n"
         "2: slip law (exact state update at the step's slip rate).")
        ;
    /*
    Example of bulk modulus of rock-forming minerals
    Quartz (SiO₂) 37 GPa
    Feldspar 60-75 GPa
    Olivine ((Mg, Fe)₂SiO₄) 125-130 GPa
    Pyroxene (e.g., Enstatite MgSiO₃, Diopside CaMgSi₂O₆) 100-110 GPa
    Garnet (e.g., Almandine Fe₃Al₂(SiO₄)₃, Pyrope Mg₃Al₂(SiO₄)₃) 170-180 GPa
    Muscovite (a type of mica) 55 GPa
    Calcite (CaCO₃) 70-75 GPa
    Dolomite (CaMg(CO₃)₂) 90 GPa
    Amphibole (e.g., Hornblende) 80-90 GPa
    */
    cfg.add_options()
        ("slip_source.slip_option", opt::value<int>(&p.source.slip_option)->default_value(0),
         "Prescribed fault slip, applied as an eigenstrain in a band of elements around the fault.\n"
         "0: none.\n"
         "1: one rectangular patch (a segment in 2D) set by the slip_source.patch_* parameters.\n"
         "2: one patch from an earthquake: slip_source.magnitude, slip_source.hypocenter and the mechanism\n"
         "   slip_source.patch_strike/dip/rake; slip_source.scaling_relation_option sizes it, and the slip\n"
         "   gives the moment with the band's shear modulus.\n"
         "3: the patches listed in slip_source.subfault_filename (utils/slip_source.py writes one\n"
         "   from a finite-fault model).\n"
         "Coordinates: x east, y north, z up. In 2D only in-plane dip slip can be prescribed.")
        ("slip_source.slip_start_time_in_yr", opt::value<double>(&p.source.slip_start_time_in_yr)->default_value(0),
         "Time when the slip starts (in years, >= 0).")
        ("slip_source.slip_duration_in_yr", opt::value<double>(&p.source.slip_duration_in_yr)->default_value(0),
         "Duration of the linear ramp of the slip (in years). 0: all of it in the first step after the start.")
        ("slip_source.band_halfwidth", opt::value<double>(&p.source.band_halfwidth)->default_value(1.0),
         "Half-width of the band of elements that carries the slip, as multiples of mesh.resolution. "
         "The elements whose centroids lie this close to the patch plane are selected, and the "
         "eigenstrain is scaled by their total volume, so the moment does not depend on the mesh.")
        ("slip_source.patch_center", opt::list()->default_value("[]"),
         "Center of the patch '[x, y, z]' (2D: '[x, z]'), in meters; z is negative below the surface.")
        ("slip_source.patch_strike", opt::value<double>(&p.source.patch_strike)->default_value(0),
         "Strike of the patch (in degrees, clockwise from north, the +y direction). "
         "In 2D, 0 dips toward +x and 180 toward -x.")
        ("slip_source.patch_dip", opt::value<double>(&p.source.patch_dip)->default_value(90),
         "Dip of the patch (in degrees from the horizontal, in (0, 90]).")
        ("slip_source.patch_rake", opt::value<double>(&p.source.patch_rake)->default_value(0),
         "Rake of the slip (in degrees, Aki and Richards: 0 left-lateral, 90 thrust, -90 normal). "
         "In 2D it must be 90 or -90.")
        ("slip_source.patch_length", opt::value<double>(&p.source.patch_length)->default_value(0),
         "Length of the patch along strike (in meters). 3D only.")
        ("slip_source.patch_width", opt::value<double>(&p.source.patch_width)->default_value(0),
         "Width of the patch down dip (in meters).")
        ("slip_source.patch_slip", opt::value<double>(&p.source.patch_slip)->default_value(0),
         "Slip of the hanging wall relative to the footwall (in meters).")
        ("slip_source.magnitude", opt::value<double>(&p.source.magnitude)->default_value(0),
         "Moment magnitude Mw of the earthquake (slip_option 2).")
        ("slip_source.hypocenter", opt::list()->default_value("[]"),
         "Hypocenter '[x, y, z]' (2D: '[x, z]'), in meters (slip_option 2). The patch is centered "
         "on it, or moved down dip until its top edge is at z = 0 if it would reach above.")
        ("slip_source.scaling_relation_option", opt::value<int>(&p.source.scaling_relation_option)->default_value(1),
         "Size of the patch of slip_option 2 from the magnitude.\n"
         "1: Wells and Coppersmith (1994, table 2A): subsurface rupture length and down-dip width "
         "for strike-slip, reverse or normal faulting, by the rake.")
        ("slip_source.subfault_filename", opt::value<std::string>(&p.source.subfault_filename)->default_value(""),
         "Table of patches (slip_option 3): one per line, 'x y z strike dip rake slip length width' "
         "in meters and degrees, (x, y, z) the patch center in the model; '#' starts a comment. "
         "In 2D y and length are ignored.")
        ;

    /* These parameters will enable additional debugging output. DO NOT document these parameters
       in defaults.cfg. */
    cfg.add_options()
        ("debug.dt", opt::value<bool>(&p.debug.dt)->default_value(false),
         "Print all dt criteria")
        ;
}


static void read_parameters_from_file(const char* filename, opt::Registry &cfg)
{
    try {
        cfg.read_file(filename);
    }
    catch (const opt::ConfigError& e) {
        std::cerr << "Error reading config_file '" << filename << "'\n";
        std::cerr << e.what() << "\n";
        die(e.bad_value ? EXIT_CONFIG_VALUE : EXIT_CONFIG);
    }
    catch (const std::exception& e) {
        // Anything the parser did not foresee is still a problem with the file, not
        // a crash of the run.
        std::cerr << "Error reading config_file '" << filename << "'\n";
        std::cerr << e.what() << "\n";
        die(EXIT_CONFIG);
    }
}


template<class T>
static int read_numbers(const std::string &input, std::vector<T> &vec, int len)
{
    /* Read 'len' numbers from input.
     * The format of input must be '[n0, n1, n2]' or '[n0, n1, n2,]' (with a trailing ,),
     * for len=3.
     */

    std::istringstream stream(input);
    vec.resize(len);

    char sentinel;

    stream >> sentinel;
    if (sentinel != '[') return 1;

    for (int i=0; i<len; ++i) {
        stream >> vec[i];

        if (i == len-1) break;

        // consume ','
        char sep;
        stream >> sep;
        if (sep != ',') return 1;
    }

    stream >> sentinel;
    if (sentinel == ',') stream >> sentinel;
    if (sentinel != ']') return 1;

    if (! stream.good()) return 1;

    // success
    return 0;
}


// Read exactly len numbers from key name; len_name says what sets len.
// With one_for_all, a single number is also accepted and repeated len times.
template<class T>
static void get_numbers(const opt::Registry &vm, const char *name,
                        std::vector<T> &values, int len, const char *len_name,
                        bool one_for_all=false)
{
    if ( ! vm.count(name) ) {
        die_error(EXIT_CONFIG_VALUE, name, " is not provided.");
    }
    if (len < 0) {
        die_error(EXIT_CONFIG_VALUE, name, " cannot list ", len, " numbers (", len_name, ").");
    }

    std::string str = vm.str(name);
    int err = read_numbers(str, values, len);
    if (err && one_for_all) {
        err = read_numbers(str, values, 1);
        if (!err) {
            const T v = values[0];
            values.assign(len, v);
        }
    }

    if (err) {
        die_error(EXIT_CONFIG_VALUE, name, " must list ", len,
                  (len == 1 ? " number (" : " numbers ("), len_name, ")",
                  (one_for_all && len != 1 ? " or 1 for all" : ""), " as '[d0, d1, ...]', got '",
                  str, "'.");
    }
}


static double checked_biot(int m, double kd, double ks, bool supplied, double alpha)
{
    if (!(kd > 0 && kd <= ks && std::isfinite(ks)))
        die(EXIT_CONFIG_VALUE, "Hydraulics requires 0 < bulk_modulus <= bulk_modulus_s, both finite.");
    const double derived = (ks-kd)/ks;
    if (supplied && !(std::fabs(alpha-derived) <= 8*std::numeric_limits<double>::epsilon()))
        die_error(EXIT_CONFIG_VALUE, "Inconsistent Biot coefficient for material ", m,
                  ". mat.biot_coeff and mat.bulk_modulus_s must satisfy alpha = 1 - Kd/Ks.");
    return derived;
}


// Spherical modified DEM. Invert the drained measurement for the solid
// shear modulus and the rigidity endpoint, then evaluate at the initial
// porosity. See benchmarks/poromechanics/pore-storage.md for the equations.
static void initialize_reference_material(Param &p, int m, double ref, bool has_biot,
                                          const double_vec &grain_bulk)
{
    Mat &mat = p.mat;
    const double phi = p.ic.porosity[m];
    double &kd = mat.bulk_modulus[m], &g = mat.shear_modulus[m], &a = mat.biot_coeff[m];
    if (!grain_bulk.empty()) a = checked_biot(m, kd, grain_bulk[m], has_biot, a);
    if (!(ref > 0 && ref <= a && a < 1 && kd > 0 && g > 0 && mat.ti_stiffness.empty()))
        die_error(EXIT_CONFIG_VALUE, "Material ", m, " needs positive isotropic K, G and "
                  "0 < mat.reference_porosity <= biot_coeff < 1 to change the initial porosity.");
    const double ks = grain_bulk.empty() ? kd/(1-a) : grain_bulk[m];
    const double b = g/kd, B = .75;
    // x = log(Gs/Gref). Kref/Ks decreases monotonically from 1 to
    // at most 1-alpha on this interval. Use expm1 near the dense end.
    double lo = 0, hi = -2.5*std::log1p(-a);
    for (;;) {
        const double x = (lo+hi)/2;
        if (x == lo || x == hi) break;
        const double change = (B/b)*std::expm1(-.6*x);
        const double residual = a < .5 ? -std::expm1(-.4*x)-std::exp(-.4*x)*change-a :
                                         (1-a)-std::exp(-.4*x)*(1+change);
        if (residual < 0) lo = x;
        else hi = x;
    }
    const double x = (lo+hi)/2;
    const double gs = b == B ? B*ks : g*std::exp(x), bs = gs/ks;
    const double t_ref = .5*x-std::log1p((b-B)*std::expm1(.6*x)/(b+B))/6;
    double limit = ref/(-std::expm1(-t_ref));
    if (std::fabs(limit-1) <= 32*std::numeric_limits<double>::epsilon()) limit = 1;
    if (phi == ref && limit > 1) {
        std::cerr << "Warning: material " << m << " has inferred DEM rigidity limit " << limit
                  << " > 1. Retaining the reference Biot law.\n";
        return;
    }
    if (!(phi < limit && limit <= 1 && bs > 0 && std::isfinite(bs)))
        die_error(EXIT_CONFIG_VALUE, "Material ", m, " requires initial porosity below the "
                  "modified DEM rigidity limit and a limit at most one. Inferred limit: ", limit);

    const FrameCurve curve{ks,gs,limit};
    if (p.control.fluid_mass_option == 1) {
        if (mat.frames.empty()) mat.frames.resize(mat.nmat);
        mat.frames[m] = curve;
    }
    if (phi == ref) return;
    const auto initial = curve.at(phi);
    kd = initial.bulk;
    g = initial.shear;
    a = initial.biot;
    if (!(kd > 0 && g > 0 && phi <= a && a < 1 && std::isfinite(kd) && std::isfinite(g)))
        die_error(EXIT_CONFIG_VALUE, "Material ", m, " has an unrepresentable initial DEM state.");

    // Mix the permeabilities at the actual start, before any element
    // averaging. A closed solid needs a positive anchor to reopen.
    double &k = mat.hydraulic_perm[m];
    if (phi > 0 && mat.hydraulic_permeability_evolves()) {
        if (k > 0) {
            k = mat.permeability_evolution_option == 1 ? kozeny_carman(k,ref,phi) :
                k*std::pow(phi/ref, mat.permeability_exponent[m]);
            if (!(k > 0 && std::isfinite(k)))
                die_error(EXIT_CONFIG_VALUE, "Unrepresentable initial permeability for material ", m);
        }
        mat.permeability_reference_porosity[m] = phi;
    }
}


// Reference loading is one plane-strain shear face. The ratio of plastic
// volume strain to half the principal strain difference is 2 sin(psi).
// Integrate the positive part of the angle law through the end of weakening.
static double reference_dilation(double start, double end, double psi0, double psi1)
{
    const double a = std::max(0.,psi0)*DEG2RAD, b = std::max(0.,psi1)*DEG2RAD;
    double span = end-start;
    if (psi0*psi1 < 0) span *= std::fabs((psi0 > 0 ? psi0 : psi1)/(psi0-psi1));
    const double half = (b-a)*.5;
    const double mean = std::sin(.5*(a+b))*(half == 0 ? 1 : std::sin(half)/half);
    return 2*(start*std::sin(a)+span*mean);
}

static void resolve_dilation_limits(Param &p)
{
    Mat &mat = p.mat;
    const bool active = p.control.porosity_evolution_option && (mat.rheol_type & MatProps::rh_plastic);
    bool signed_flow = false;
    for (int m = 0; m < mat.nmat; ++m) {
        double &limit = mat.critical_state_porosity[m];
        const double ref = p.ic.porosity[m];
        if (limit != 0 && !(active && ref < limit && limit < 1))
            die(EXIT_CONFIG_VALUE, "mat.critical_state_porosity requires evolving plastic pores and "
                "must be zero (automatic) or between initial porosity and one.");
        if (!active) continue;
        const double d0 = mat.dilation_angle0[m], d1 = mat.dilation_angle1[m];
        if (!(std::fabs(d0) < 90 && std::fabs(d1) < 90))
            die(EXIT_CONFIG_VALUE, "Dilation angles must be strictly between -90 and 90 degrees.");
        signed_flow |= d0 != 0 || d1 != 0;
        if (d0 <= 0 && d1 <= 0) {
            if (limit == 0) limit = ref;
            continue;
        }
        if (limit != 0) continue;
        const double start = mat.pls0[m], end = mat.pls1[m];
        if (!(0 <= start && start <= end && std::isfinite(end)))
            die(EXIT_CONFIG_VALUE, "Automatic critical state porosity requires 0 <= pls0 <= pls1.");
        const double strain = reference_dilation(start,end,d0,d1);
        limit = ref - (mat.failure_pressure_coeff[m]-ref)*std::expm1(-strain);
        if (!(ref < limit && limit < 1))
            die_error(EXIT_CONFIG_VALUE,"Cannot estimate mat.critical_state_porosity for material ",m,
                      ". Check pls0, pls1 and failure_pressure_coeff or supply a measured limit.");
    }
    if (!signed_flow) mat.critical_state_porosity.clear();
}

// Read count numbers per material from key: one group for all materials, or
// one group per material in material ID order.
static void get_material_groups(const opt::Registry &vm, const char *key, int count, int nmat,
                                double_vec &values, const char *group_name)
{
    if (read_numbers(vm.str(key), values, count) == 0) {
        values.resize(std::size_t(count) * nmat);
        for (int m = 1; m < nmat; ++m)
            std::copy_n(values.begin(), count, values.begin() + std::size_t(m) * count);
        return;
    }
    get_numbers(vm, key, values, count * nmat, group_name);
}

// Cartesian factors [xx, yy, zz, xy, xz, yz] of one transport law. TI factors
// [plane, axial] give plane*I + (axial - plane)*n*n^T for the unit axis n.
static double_vec diffusion_shape(const char *key, const double *entries, const double *axis)
{
    double_vec components;
    if (axis) {
        const double plane = entries[0], axial = entries[1];
        if (!(plane > 0 && axial > 0 && std::isfinite(plane) && std::isfinite(axial)))
            die_error(EXIT_CONFIG_VALUE, key, " requires positive finite TI multipliers.");
        const double contrast = axial - plane;
        const double x = axis[0], y = axis[1], z = axis[2];
        components = {plane + contrast*x*x, plane + contrast*y*y, plane + contrast*z*z,
                      contrast*x*y, contrast*x*z, contrast*y*z};
    } else {
        components.assign(entries, entries + KELVIN_DIM);
    }
    if (!std::all_of(components.begin(), components.end(), [](double x) { return std::isfinite(x); }) ||
        !DiffusionShape(components).is_positive_definite())
        die_error(EXIT_CONFIG_VALUE, key, " must be finite and positive definite in the modeled dimensions.");
    return components;
}

// One Cartesian shape per material from the TI ratios or the factor tensor of
// a transport law; without either key the law stays isotropic.
static void read_transport_shapes(const opt::Registry &vm, const char *ti_key, const char *tensor_key,
                                  const Mat &mat, std::vector<double_vec> &shapes)
{
    const bool ti = vm.count(ti_key) != 0;
    if (ti && vm.count(tensor_key))
        die_error(EXIT_CONFIG_VALUE, "Specify only one of ", ti_key, " and ", tensor_key, ".");
    const char *key = ti ? ti_key : tensor_key;
    if (!vm.count(key)) return;
    constexpr int ti_factors = 2;
    const int width = ti ? ti_factors : KELVIN_DIM;
    double_vec entries;
    get_material_groups(vm, key, width, mat.nmat, entries,
                        ti ? "a pair for all materials or one per material"
                           : "six for all materials or six per material");
    for (int m = 0; m < mat.nmat; ++m)
        shapes.push_back(diffusion_shape(key, &entries[std::size_t(m) * width],
                                         ti ? mat.ti_axes[m].data() : nullptr));
#ifdef ACC
    if (shapes_differ(shapes))
        die_error(EXIT_CONFIG_VALUE, key, " with shapes that differ between materials requires a CPU executable.");
#endif
}

static void read_anisotropy(const opt::Registry &vm, Param &p)
{
    Mat &mat = p.mat;
    const bool elasticity = vm.count("mat.ti_stiffness") != 0;
    const bool viscosity = vm.count("mat.ti_viscosity_ratios") != 0;
    const bool uses_axis = elasticity || viscosity || vm.count("mat.ti_permeability_ratios") ||
                           vm.count("mat.ti_conductivity_ratios");
    if (vm.count("mat.ti_axis") && !uses_axis)
        die(EXIT_CONFIG_VALUE, "mat.ti_axis requires TI stiffness, viscosity, permeability or conductivity ratios.");
    if (uses_axis) {
        double_vec a;
        if (vm.count("mat.ti_axis"))
            get_material_groups(vm, "mat.ti_axis", FULL_NDIMS, mat.nmat, a,
                                "x, y, z for all materials or for each material");
        else
            for (int m = 0; m < mat.nmat; ++m) a.insert(a.end(), {0, 0, 1});
        for (std::size_t i = 0; i < a.size(); i += FULL_NDIMS) {
            const double norm = std::hypot(a[i], a[i+1], a[i+2]);
            if (!(norm > 0 && std::isfinite(norm)))
                die(EXIT_CONFIG_VALUE, "mat.ti_axis must be nonzero and finite.");
#ifndef THREED
            if (a[i+1] != 0) die(EXIT_CONFIG_VALUE, "2D TI requires the axis to lie in the x-z plane.");
#endif
            mat.ti_axes.push_back({a[i]/norm, a[i+1]/norm, a[i+2]/norm});
        }
    }
    read_transport_shapes(vm, "mat.ti_permeability_ratios", "mat.permeability_factor_tensor",
                          mat, mat.permeability_shapes);
    read_transport_shapes(vm, "mat.ti_conductivity_ratios", "mat.conductivity_factor_tensor",
                          mat, mat.conductivity_shapes);
    if (!elasticity && !viscosity) return;
#if defined(ACC) || defined(USEMPI)
    die(EXIT_CONFIG_VALUE, "TI rheology requires a non-MPI CPU executable.");
#endif
    const bool maxwell = mat.rheol_type == MatProps::rh_maxwell;
    if (!maxwell && (mat.rheol_type != MatProps::rh_elastic || viscosity))
        die(EXIT_CONFIG_VALUE, "TI stiffness requires elastic or maxwell rheology. TI viscosity requires maxwell.");
    if (elasticity && p.control.has_thermal_pressurization)
        die(EXIT_CONFIG_VALUE, "Thermal pressurization requires isotropic elastic stiffness.");
    if (maxwell && !(mat.visc_min > 0 && std::isfinite(mat.visc_max)))
        die(EXIT_CONFIG_VALUE, "TI Maxwell rheology requires finite positive viscosity limits.");
    if (p.control.has_PT || p.control.use_global_velocity_scaling)
        die(EXIT_CONFIG_VALUE, "TI rheology requires explicit mechanics without global velocity scaling.");
    if (p.control.is_using_mixed_stress)
        die(EXIT_CONFIG_VALUE, "TI rheology requires mixed stress to be off.");
    if (p.control.has_hydraulic_diffusion && !p.control.has_poroelastic_pressure_feedback)
        die(EXIT_CONFIG_VALUE, "TI rheology with hydraulics requires strain-coupled Biot pressure feedback.");
#ifndef THREED
    if (!mat.is_plane_strain)
        die(EXIT_CONFIG_VALUE, "2D TI rheology requires mat.is_plane_strain = yes.");
#endif
    if (elasticity) {
        if (!vm.defaulted("mat.bulk_modulus") || !vm.defaulted("mat.shear_modulus"))
            die(EXIT_CONFIG_VALUE, "mat.ti_stiffness sets the elastic moduli: omit mat.bulk_modulus and mat.shear_modulus.");
        constexpr int love_coefficients = 5;
        double_vec values;
        get_material_groups(vm, "mat.ti_stiffness", love_coefficients, mat.nmat, values,
                            "five for all materials or five per material");
        for (int m = 0; m < mat.nmat; ++m) {
            const double *x = &values[std::size_t(m) * love_coefficients];
            const TIStiffness c{x[0], x[1], x[2], x[3], x[4]};
            // Positive elastic energy of hexagonal symmetry (Mouhat and Coudert, 2014):
            // C11 > |C12|, C44 > 0 and C13^2 < C33 (C11 + C12) / 2.
            if (!std::all_of(x, x + love_coefficients, [](double v) { return std::isfinite(v); }) ||
                !(c.a > c.n && c.c > 0 && c.l > 0 && c.n > 0 &&
                  std::abs(c.f) / std::sqrt(c.c) < std::sqrt(c.a - c.n)))
                die_error(EXIT_CONFIG_VALUE, "TI stiffness must have positive elastic energy for material ", m, ".");
            const double k = c.reuss_bulk_modulus(), g = c.reuss_shear_modulus();
            if (!(k > 0 && std::isfinite(k) && g > 0 && std::isfinite(g)))
                die_error(EXIT_CONFIG_VALUE, "TI stiffness of material ", m, " exceeds the floating-point range.");
            mat.ti_stiffness.push_back(c);
            mat.bulk_modulus[m] = k;
            mat.shear_modulus[m] = g;
        }
    } else {
        for (int m = 0; m < mat.nmat; ++m) {
            const double k = mat.bulk_modulus[m], g = mat.shear_modulus[m];
            if (!(k > 0 && std::isfinite(k) && g > 0 && std::isfinite(g)))
                die(EXIT_CONFIG_VALUE, "TI viscosity requires a positive finite bulk_modulus and shear_modulus.");
        }
    }
    if (viscosity) {
        get_material_groups(vm, "mat.ti_viscosity_ratios", FULL_NDIMS, mat.nmat, mat.ti_viscosity_ratios,
                            "three for all materials or three per material");
        for (double ratio : mat.ti_viscosity_ratios)
            if (!(ratio > 0 && ratio * mat.visc_min > 0 && std::isfinite(ratio * mat.visc_max)))
                die(EXIT_CONFIG_VALUE, "TI viscosity ratios must produce finite positive mode viscosities.");
    }
}

// Read n coordinates per point. In 2D z_list() names the vertical list so
// callers can handle the monitor's legacy coordinate alias.
template<class F>
static void get_points(const opt::Registry &vm, const std::string &section, int n,
                       double_vec &x, double_vec &y, double_vec &z, const F &z_list,
                       const std::string &prefix = "points_")
{
    const std::string count = section + ".num_points";
    const auto read = [&](const std::string &name, double_vec &v) {
        get_numbers(vm, (section + "." + name).c_str(), v, n, count.c_str());
    };
    read(prefix+"x", x);
#ifdef THREED
    read(prefix+"y", y);
    read(prefix+"z", z);
#else
    read(z_list(), z);
#endif
}


// Convert n points from unit (mm, cm, m or km) to metres. Returns the factor, or 0
// for any other unit, leaving the points unchanged.
static double points_to_metres(const std::string &unit, int n,
                               double_vec &x, double_vec &y, double_vec &z)
{
    double scale;
    if (unit == "mm") scale = 1e-3;
    else if (unit == "cm") scale = 1e-2;
    else if (unit == "m") scale = 1;
    else if (unit == "km") scale = 1e3;
    else return 0;
    for (int i = 0; i < n; ++i) {
        x[i] *= scale;
#ifdef THREED
        y[i] *= scale;
#endif
        z[i] *= scale;
    }
    return scale;
}


static void parse_period(const opt::Registry &vm, int count, const std::string &count_name,
                         const std::string &name, double_vec &times, double_vec &ratios,
                         double time_scale = 1)
{
    if (count < 1)
        die_error(EXIT_CONFIG_VALUE, count_name, " must be positive.");
    const std::string time_name = name + "_time_in_yr";
    get_numbers(vm, time_name.c_str(), times, count, count_name.c_str());
    get_numbers(vm, (name + "_ratio").c_str(), ratios, count, count_name.c_str());
    if (!std::is_sorted(times.begin(), times.end()))
        die_error(EXIT_CONFIG_VALUE, time_name, " must be non-decreasing.");
    if (time_scale != 1)
        for (double &t : times) t *= time_scale;
}


// Stop with msg unless every value in the lists is finite.
static void require_finite(std::initializer_list<const double_vec*> lists, const char *msg)
{
    for (const double_vec *v : lists)
        for (double x : *v)
            if (! std::isfinite(x)) die(EXIT_CONFIG_VALUE, msg);
}


// stress_bc_* loads global component k of each facet with S n_k, n being the facet's
// area-weighted normal. Refuse what adds nothing: an unknown type and the
// y walls in 2D. A tangential component stays: it is zero on a flat side but loads a
// tilted facet. So does a component the velocity code holds: where the side meets an n
// boundary, the edge map passes the load on to the other components.
static void check_stress_bcs(const Param &p)
{
    for (int i=0; i<nbdrytypes_hydro; ++i) {
        const int code = p.bc.*side_stress_code[i];
        if (code == 0) continue;
        const std::string key = std::string("bc.stress_bc_") + side_name[i];
#ifndef THREED
        if (i == iboundy0 || i == iboundy1) {
            die_error(EXIT_CONFIG_VALUE, key, " = ", code, ": 2D has no y walls.");
        }
        const int axis = (code == 1) ? 0 : (code == 3) ? 1 : -1;
#else
        const int axis = (code >= 1 && code <= 3) ? code - 1 : -1;
#endif
        if (axis < 0 && code != 4) {
            die_error(EXIT_CONFIG_VALUE, key, " = ", code, " is not ",
                      (NDIMS == 3 ? "1 (x), 2 (y), 3 (z) or 4 (facet normal)"
                                  : "1 (x), 3 (z) or 4 (facet normal)"), ".");
        }
    }
}


// One line per side, which tests/functional/bc/run_bc_cases.py checks.
static void print_bc_table(const Param &p)
{
    const char *axes = (NDIMS == 3) ? "xyz" : "xz";
    for (int i=0; i<nbdrytypes; ++i) {
#ifndef THREED
        if (i == iboundy0 || i == iboundy1) continue;
#endif
        const SideBC &s = p.bc.side[i];
        std::cout << "[bc][side] name=" << side_name[i] << " frame=";
        if (i >= iboundn0)
            std::cout << (s.horizontal_normal ? "horizontal-normal" : "normal");
        else
            for (int d=0; d<NDIMS; ++d)
                std::cout << (d ? "," : "") << (frame_sign(i, d) < 0 ? '-' : '+')
                          << axes[frame_axis(i, d)];
        std::cout << " types=" << std::string(s.type, NDIMS) << " values=";
        for (int d=0; d<NDIMS; ++d) std::cout << (d ? "," : "") << s.value[d];
        std::cout << " normal_follows_period=" << s.normal_follows_period << " taper=" << s.taper
                  << " support=" << s.support << " max_speed=" << s.max_speed
                  << " release_time=";
        if (s.release_time == std::numeric_limits<double>::max()) std::cout << "none";
        else std::cout << s.release_time;
        std::cout << " stress=";
        if (s.stress_axis < 0) std::cout << "none";
        else if (s.stress_axis == SideBC::facet_normal_stress)
            std::cout << "facet-normal:" << s.stress_value;
        else std::cout << axes[s.stress_axis] << ':' << s.stress_value;
        std::cout << '\n';
    }
}


// Keep a parsed integer code and its scalar in the legacy fields. A nonempty vbc_text
// after parsing contains the component letters, with values in vbc_component_values.
static void read_side_bcs(const opt::Registry &vm, Param &p)
{
    BC &bc = p.bc;
    for (int i=0; i<nbdrytypes; ++i) {
        const std::string key = std::string("bc.vbc_") + side_name[i];
        const std::string value_key = std::string("bc.vbc_val_") + side_name[i];
        // The raw text, without the quotes a code may carry.
        std::string &text = bc.vbc_text[i];
        text = opt::detail::unquoted(text);
        const std::string list = vm.str(value_key);
        std::vector<double> numbers;
        char *end = nullptr;
        const long code = std::strtol(text.c_str(), &end, 10);
        if (!text.empty() && *end == '\0') {
            if (code < std::numeric_limits<int>::min() || code > std::numeric_limits<int>::max()) {
                die_error(EXIT_CONFIG_VALUE, key, " = ", text, " is out of range.");
            }
            if (read_numbers(list, numbers, 1)) {
                die_error(EXIT_CONFIG_VALUE, value_key, " takes one number with an integer ", key,
                          ", got '", list, "'.");
            }
            bc.*side_vbc_code[i] = static_cast<int>(code);
            bc.*side_vbc_value[i] = numbers[0];
            for (int d=0; d<NDIMS; ++d) bc.vbc_component_values[i][d] = 0;
            text.clear();
            continue;
        }
        // Letters leave the code and its scalar unused; give them a value, as
        // validate_parameters and convert_bc_codes copy every side's.
        bc.*side_vbc_code[i] = 0;
        bc.*side_vbc_value[i] = 0;

        if (text.size() != NDIMS || text.find_first_not_of("vft") != std::string::npos) {
            die_error(EXIT_CONFIG_VALUE, key, " must be an integer code or ", NDIMS,
                      " letters from v (velocity), t (traction) and f (free), one per component "
                      "of the side's frame, got '", text, "'.");
        }
#ifndef THREED
        if (i == iboundy0 || i == iboundy1) {
            die_error(EXIT_CONFIG_VALUE, key, " = ", text, ": 2D has no y walls.");
        }
#endif
        if (read_numbers(list, numbers, NDIMS)) {
            die_error(EXIT_CONFIG_VALUE, value_key, " must list ", NDIMS, " numbers, one per letter of ",
                      key, " = ", text, ", got '", list, "'.");
        }
        for (int d=0; d<NDIMS; ++d) bc.vbc_component_values[i][d] = numbers[d];
        if (i < 4 && bc.*side_vbc_lateral[i] != 0) {
            die_error(EXIT_CONFIG_VALUE, "bc.vbc_val_", side_name[i], "_l is for the integer codes; with ",
                      key, " = ", text, ", give the tangential values in ", value_key, ".");
        }
        if (i < nbdrytypes_hydro && bc.*side_stress_code[i] != 0) {
            die_error(EXIT_CONFIG_VALUE, "bc.stress_bc_", side_name[i], " is for the integer codes; with ",
                      key, " = ", text, ", give a traction as t.");
        }
        if (i >= iboundn0) {
            // An n boundary holds the velocity of its normal, of every component with the
            // tangential values 0, or of none; the others can carry tractions.
            std::string held = text;
            for (char &c : held) c = (c == 'v') ? 'v' : '-';
            const std::string normal = "v" + std::string(NDIMS - 1, '-');
            const std::string all(NDIMS, 'v'), none(NDIMS, '-');
            bool zero_tangents = true;
            for (int d=1; d<NDIMS; ++d) zero_tangents = zero_tangents && numbers[d] == 0;
            if (!(held == normal || held == none || (held == all && zero_tangents))) {
                die_error(EXIT_CONFIG_VALUE, key, " = ", text, ": an n boundary holds the velocity of "
                          "its normal only, of every component with tangential values 0, or of none.");
            }
        }
    }
}


#ifdef USEMPI
// The values of the options that choose code inside the distributed kernels, each
// checked against the MPI backend: its fields are in mpi_local_fields.hpp and
// tests/functional/mpi compares it with a serial run. An MPI build refuses any other
// value, which would otherwise run without the fields it needs on the compute ranks.
// Add a value here only once it passes those checks (doc/mpi.md, "Adding a
// distributed kernel"). Work on rank zero's full mesh (remeshing, phase changes,
// surface processes, markers) needs no entry.
static void check_mpi_support(const Param& p)
{
    struct Checked { const char* name; int value; int first, last; };
    const Checked options[] = {
        {"control.damping_option", p.control.damping_option, 0, 4},
        {"control.PT_option", p.control.PT_option, 0, 1},
        {"control.fluid_mass_option", p.control.fluid_mass_option, 0, 1},
        {"control.porosity_evolution_option", p.control.porosity_evolution_option, 0, 2},
        {"mat.permeability_evolution_option", p.mat.permeability_evolution_option, 0, 2},
        {"control.rsf_slip_rate_projection_option", p.control.rsf_slip_rate_projection_option, 0, 1},
        {"control.porosity_evolution_option", p.control.porosity_evolution_option, 0, 0},
        {"bc.datum_relax_steps", p.bc.datum_relax_steps, 0, 0},
        {"slip_source.slip_option", p.source.slip_option, 0, 3},
    };
    for (const Checked& option : options) {
        if (option.value < option.first || option.value > option.last) {
            die_error(EXIT_CONFIG_VALUE, option.name, " = ", option.value,
                      " has not been checked with MPI; this build accepts ", option.first, " to ",
                      option.last, ".");
        }
    }
    const int stress_bc[] = {p.bc.stress_bc_x0, p.bc.stress_bc_x1, p.bc.stress_bc_y0,
                             p.bc.stress_bc_y1, p.bc.stress_bc_z0, p.bc.stress_bc_z1};
    struct Feature { const char* name; bool used; };
    const Feature features[] = {
        {"bc.vbc_z1 = 8", p.bc.vbc_z1 == 8},
        {"control.has_highpass_damping", p.control.has_highpass_damping},
        {"bc.stress_bc_* = 4", std::find(std::begin(stress_bc), std::end(stress_bc), 4) != std::end(stress_bc)},
    };
    for (const Feature& feature : features) {
        if (feature.used) {
            std::cerr << "Error: " << feature.name << " has not been checked with MPI; "
                      << "use a build without MPI.\n";
            die(EXIT_CONFIG_VALUE);
        }
    }
}
#endif

static void parse_point_source(const opt::Registry &vm, const Param &p,
                               const char *section, Injection &source, bool fluid)
{
    const std::string group = std::string(section)+".";
    const std::string point = group+"point_";
    const auto key = [&point](const char *name) { return point+name; };
    const auto fail = [section](const char *why) {
        const std::string text = std::string(section)+": "+why;
        die(EXIT_CONFIG_VALUE,text.c_str());
    };
    if (source.num_points < 0) fail("num_points must be nonnegative.");
    source.enabled = source.num_points > 0;
    if (!source.enabled) return;
    if (fluid && !p.control.has_hydraulic_diffusion)
        fail("fluid sources require has_hydraulic_diffusion=true.");
    const int n = source.num_points;
    const std::string count = group+"num_points";
    const auto list = [&](const char *name, double_vec &v, bool broadcast=false) {
        const std::string name_key = key(name);
        get_numbers(vm, name_key.c_str(), v, n, count.c_str(), broadcast);
    };
    get_points(vm, section, n, source.points_x, source.points_y, source.points_z,
               []() { return "point_z"; }, "point_");
    const bool box = p.mesh.meshing_option == 1 || p.mesh.meshing_option == 2;
    const auto coordinate = [&](double &v,double lo,double hi) {
        if (!std::isfinite(v)) fail("point coordinates must be finite.");
        if (box) {
            const double tol = 5e-11*std::abs(hi-lo);
            if (v < lo-tol || v > hi+tol) fail("source point lies outside the box mesh.");
            v = std::max(lo,std::min(v,hi));
        }
    };
    for (int i=0;i<n;++i) {
        coordinate(source.points_x[i],0,p.mesh.xlength);
#ifdef THREED
        coordinate(source.points_y[i],0,p.mesh.ylength);
#endif
        coordinate(source.points_z[i],-p.mesh.zlength,0);
    }
    const std::string model = vm.str(key("rate_model"));
    const bool use_total_amount = model == "total_amount";
    if (model != "constant_rate" && !use_total_amount)
        fail("point_rate_model must be constant_rate or total_amount.");
    double_vec total_amount;
    list("rate", source.rate, true);
    list("total_amount", total_amount, true);
    list("start_time_in_yr",source.start_time,true);
    const bool end = !vm.defaulted(key("end_time_in_yr"));
    const bool duration = !vm.defaulted(key("duration_in_yr"));
    if (end && duration) fail("point_end_time_in_yr and point_duration_in_yr are mutually exclusive.");
    if (use_total_amount && !end && !duration)
        fail("point_total_amount requires an end time or duration.");
    if (end) list("end_time_in_yr",source.end_time,true);
    else if (duration) {
        double_vec span;list("duration_in_yr",span,true);
        source.end_time.resize(n);
        for (int i=0;i<n;++i) {
            if (!(span[i]>0 && std::isfinite(span[i]))) fail("durations must be finite and positive.");
            source.end_time[i]=source.start_time[i]+span[i];
        }
    } else source.end_time.assign(n,std::numeric_limits<double>::infinity());
    if (fluid && !vm.defaulted(key("temperature"))) {
        if (!p.control.has_darcy_heat_advection)
            fail("point_temperature requires control.has_darcy_heat_advection=true.");
        list("temperature",source.temperature,true);
        for (int i=0;i<n;++i)
            if (!(source.temperature[i] > 0 && std::isfinite(source.temperature[i])))
                fail("injection temperatures must be finite and positive (K).");
    }
    for (int i=0;i<n;++i) {
        if (!std::isfinite(source.rate[i]) || !std::isfinite(total_amount[i]) ||
            !std::isfinite(source.start_time[i]) ||
            ((end || duration) && !std::isfinite(source.end_time[i])))
            fail("source strengths and supplied times must be finite.");
        source.start_time[i] *= YEAR2SEC;
        if (end || duration) source.end_time[i] *= YEAR2SEC;
        if (!std::isfinite(source.start_time[i]) ||
            ((end || duration) && !std::isfinite(source.end_time[i])) ||
            !(source.end_time[i]>source.start_time[i])) fail("invalid or overflowing source interval.");
        if (use_total_amount) {
            const double span = source.end_time[i] - source.start_time[i];
            source.rate[i] = total_amount[i] / span;
            if (!std::isfinite(span) || !std::isfinite(source.rate[i]))
                fail("point_total_amount requires a finite interval and resulting rate.");
        }
    }
}

static void validate_parameters(const opt::Registry &vm, Param &p)
{
    parse_point_source(vm,p,"fluid_source",p.fluid_point_sources,true);
    parse_point_source(vm,p,"heat_source",p.heat_point_sources,false);
    if (p.bc.datum_relax_steps > 0 && (!p.bc.has_winkler_foundation || !p.control.has_moving_mesh))
        die(EXIT_CONFIG_VALUE, "bc.datum_relax_steps > 0 needs bc.has_winkler_foundation = yes and "
                               "control.has_moving_mesh = yes: the continuous datum reset relaxes the deflection "
                               "of a moving Winkler base.");
    if (p.bc.datum_relax_depth < 0)
        die(EXIT_CONFIG_VALUE, "bc.datum_relax_depth must be >= 0 (0 = three element sizes).");
    std::cout << "Checking consistency of input parameters...\n";

    {
        const std::pair<const char*, DerivedField> groups[] = {
            {"initial-position", derived_initial_position},
            {"invariants", derived_invariants},
            {"tensor-components", derived_tensor_components},
            {"principal-stress", derived_principal_stress},
            {"heat-flux", derived_heat_flux},
            {"darcy-flux", derived_darcy_flux},
            {"reference-pressure", derived_reference_pressure}};
        p.sim.derived_fields = 0;
        for (const std::string& name : vm.tokens("sim.derived_fields")) {
            unsigned bit = 0;
            std::string names;
            for (const auto& group : groups) {
                if (name == group.first) bit = group.second;
                names += std::string(" ") + group.first;
            }
            if (bit == 0)
                die_error(EXIT_CONFIG_VALUE, "sim.derived_fields lists '", name, "'. The names are:", names);
            p.sim.derived_fields |= bit;
        }
        // The list is checked also with the switch off, so a wrong name fails before the run
        // that turns the switch on.
        if (! p.sim.has_derived_fields) p.sim.derived_fields = 0;
        if ((p.sim.derived_fields & derived_darcy_flux) && ! p.control.has_hydraulic_diffusion)
            die(EXIT_CONFIG_VALUE, "sim.derived_fields = darcy-flux requires has_hydraulic_diffusion=true.");
    }

    //
    // Unspecified thermal side values use bc.surface_temperature and bc.mantle_temperature.
    {
        for (int i = 0; i < nbdrytypes_hydro; ++i) {
            const std::string value = std::string("bc.tbc_val_") + side_name[i];
            const bool bottom = i == iboundz0, top = i == iboundz1;
            const char *legacy_key = bottom ? "bc.mantle_temperature" : "bc.surface_temperature";
            const double legacy_value = bottom ? p.bc.mantle_temperature : p.bc.surface_temperature;
            const bool supplied = !vm.defaulted(value);
            const bool profile = p.bc.tbc_adiabatic[i];
            if (!profile && !vm.defaulted(std::string("bc.tbc_reference_depth_") + side_name[i]))
                die(EXIT_CONFIG_VALUE, "A thermal reference depth requires tbc_adiabatic on its face.");
            if (p.bc.tbc[i] < 0 || p.bc.tbc[i] > 1 ||
                (supplied && !std::isfinite(p.bc.tbc_value[i])))
                die(EXIT_CONFIG_VALUE, "Thermal boundaries require tbc=0/1 and finite supplied temperatures.");
            if (profile && (p.bc.tbc[i] != 1 || !std::isfinite(p.bc.tbc_reference_depth[i]) ||
                            !((supplied ? p.bc.tbc_value[i] : legacy_value) > 0.)))
                die(EXIT_CONFIG_VALUE, "A temperature profile requires tbc=1, positive temperature and finite reference depth.");
            const bool different_value = supplied && p.bc.tbc_value[i] != legacy_value;
            if ((bottom || top) && different_value && !vm.defaulted(legacy_key))
                die_error(EXIT_CONFIG_VALUE, "Conflicting boundary temperatures in ", legacy_key, " and ", value, ".");
            p.bc.has_nondefault_temperature_boundary |= profile || p.bc.tbc[i] != int(top) ||
                (p.bc.tbc[i] == 1 && different_value);
        }
    }
    // stopping condition and output interval are based on either model time or step
    //
    if ( ! (vm.count("sim.max_steps") || vm.count("sim.max_time_in_yr")) ) {
        die(EXIT_CONFIG, "Must provide either sim.max_steps or sim.max_time_in_yr");
    }
    if ( ! vm.count("sim.max_steps") )
        p.sim.max_steps = std::numeric_limits<int>::max();
    if ( ! vm.count("sim.max_time_in_yr") )
        p.sim.max_time_in_yr = std::numeric_limits<double>::max();

    // An aspect ratio: in (0,1) it would refine the wall-normal axis; a negative one means nothing,
    // and a NaN or an infinite one leaves no wall-normal size.
    if (!(p.mesh.mmg_aniso_wall_ratio == 0.0 ||
          (p.mesh.mmg_aniso_wall_ratio >= 1.0 && std::isfinite(p.mesh.mmg_aniso_wall_ratio)))) {
        std::cerr << "mesh.mmg_aniso_wall_ratio must be 0 (off) or a finite value >= 1 (aspect ratio); "
                     "a smaller ratio would refine the wall or mean nothing.\n";
        die(EXIT_CONFIG_VALUE);
    }

    if ( ! (std::isfinite(p.mat.visc_cut) && p.mat.visc_cut >= 0) )
        die_error(EXIT_CONFIG_VALUE, "mat.visc_cut (", p.mat.visc_cut, ") must be finite and >= 0 (0 = off).");
    // The viscosity limits are the two ends of a clamp; the test also stops a NaN.
    if ( ! (p.mat.visc_min <= p.mat.visc_max) ) {
        die_error(EXIT_CONFIG_VALUE, "mat.min_viscosity (", p.mat.visc_min,
                  ") must not be above mat.max_viscosity (", p.mat.visc_max, ").");
    }

    if ( ! (vm.count("sim.output_step_interval") || vm.count("sim.output_time_interval_in_yr")) ) {
        die(EXIT_CONFIG, "Must provide either sim.output_step_interval or sim.output_time_interval_in_yr");
    }
    if ( ! vm.count("sim.output_step_interval") || p.sim.output_step_interval == 0)
        p.sim.output_step_interval = std::numeric_limits<int>::max();
    if ( ! vm.count("sim.output_time_interval_in_yr") )
        p.sim.output_time_interval_in_yr = std::numeric_limits<double>::max();

    //
    // These parameters are required when restarting
    //
    if (p.sim.is_restarting) {
        if ( ! vm.count("sim.restarting_from_modelname") ) {
            die(EXIT_CONFIG, "Must provide sim.restarting_from_modelname when restarting.");
        }
        if ( ! vm.count("sim.restarting_from_frame") ) {
            die(EXIT_CONFIG, "Must provide sim.restarting_from_frame when restarting.");
        }
    }

    // Both are modulo divisors, the first one just below, so a zero is a SIGFPE.
    if (p.mesh.quality_check_step_interval < 1) {
        die(EXIT_CONFIG_VALUE, "mesh.quality_check_step_interval must be positive.");
    }
    // A restart reads the markers from a frame, so a run without them cannot restart.
    if (! p.sim.has_marker_output)
        std::cerr << "Warning: sim.has_marker_output = no: no frame holds the markers, so the run "
                     "cannot restart from any of its frames.\n";

    if (p.sim.is_outputting_averaged_fields == true)
        if (p.sim.output_step_interval != std::numeric_limits<int>::max() &&
            p.sim.output_step_interval%p.mesh.quality_check_step_interval !=0) {
            die(EXIT_CONFIG_VALUE, "sim.output_step_interval must be a multiple of mesh.quality_check_step_interval!.");
    }

    // The status line prints only on quality-check steps, so round the interval up to a
    // multiple of quality_check_step_interval.
    if (p.sim.info_display_step_interval <= 0)
        p.sim.info_display_step_interval = p.mesh.quality_check_step_interval * 100;
    if (p.sim.info_display_step_interval % p.mesh.quality_check_step_interval != 0) {
        int q = p.mesh.quality_check_step_interval;
        p.sim.info_display_step_interval = ((p.sim.info_display_step_interval + q - 1) / q) * q;
        std::cout << "  info_display_step_interval rounded up to "
                  << p.sim.info_display_step_interval
                  << " (must be a multiple of quality_check_step_interval="
                  << q << ")\n";
    }

    info_display_parse(vm.str("sim.info_display_fields"),
                       p, p.sim.info_display_field_ids);
    if (p.sim.earthquake_output_step_interval < 1) {
        die(EXIT_CONFIG_VALUE, "sim.earthquake_output_step_interval must be >= 1.");
    }
    if (p.sim.earthquake_start_factor <= 0 || p.sim.earthquake_end_factor <= 0) {
        die(EXIT_CONFIG_VALUE, "sim.earthquake_start_factor and sim.earthquake_end_factor must be > 0.");
    }
    if (p.sim.earthquake_start_factor <= p.sim.earthquake_end_factor) {
        std::cerr << "Warning: sim.earthquake_start_factor <= sim.earthquake_end_factor; "
                  << "hysteresis may be weak.\n";
    }

    // these parameters are required in mesh.meshing_elem_shape >= 1
#ifdef THREED
    if (p.mesh.meshing_elem_shape == 2) {
        die(EXIT_UNSUPPORTED_DIM, "mesh.meshing_elem_shape == 2 is not available in 3D.");
    }
#endif
    if (p.mesh.meshing_elem_shape >= 1) {
        if ( p.mesh.meshing_option != 1) {
            die(EXIT_UNSUPPORTED_DIM, "mesh.meshing_elem_shape >= 1 is only for mesh.meshing_option == 1.");
        }
    }

    //
    // mesh.refined_zone{x,y,z}, read only for mesh.meshing_option == 2
    //
    if (p.mesh.meshing_option == 2) {
        /* get 2 numbers from the string */
        double_vec tmp;
        int err;
        std::string str;
        str = vm.str("mesh.refined_zonex");
        err = read_numbers(str, tmp, 2);
        if (err || tmp[0] < 0 || tmp[1] > 1 || tmp[0] > tmp[1]) {
            die_error(EXIT_CONFIG_VALUE, "incorrect value for mesh.refined_zonex,\n",
                      "       must be in this format '[d0, d1]', 0 <= d0 <= d1 <= 1.");
        }
        p.mesh.refined_zonex.first = tmp[0];
        p.mesh.refined_zonex.second = tmp[1];
#ifdef THREED
        str = vm.str("mesh.refined_zoney");
        err = read_numbers(str, tmp, 2);
        if (err || tmp[0] < 0 || tmp[1] > 1 || tmp[0] > tmp[1]) {
            die_error(EXIT_CONFIG_VALUE, "incorrect value for mesh.refined_zoney,\n",
                      "       must be in this format '[d0, d1]', 0 <= d0 <= d1 <= 1.");
        }
        p.mesh.refined_zoney.first = tmp[0];
        p.mesh.refined_zoney.second = tmp[1];
#endif
        str = vm.str("mesh.refined_zonez");
        err = read_numbers(str, tmp, 2);
        if (err || tmp[0] < 0 || tmp[1] > 1 || tmp[0] > tmp[1]) {
            die_error(EXIT_CONFIG_VALUE, "incorrect value for mesh.refined_zonez,\n",
                      "       must be in this format '[d0, d1]', 0 <= d0 <= d1 <= 1.");
        }
        p.mesh.refined_zonez.first = tmp[0];
        p.mesh.refined_zonez.second = tmp[1];
    }

    // Each range test below is written so that a NaN fails it too.
    if (!(p.mesh.smallest_size >= 0 && std::isfinite(p.mesh.smallest_size)))
        die(EXIT_CONFIG_VALUE, "mesh.smallest_size must be finite and nonnegative.");
    if (!(p.mesh.largest_size > 0 && std::isfinite(p.mesh.largest_size)))
        die(EXIT_CONFIG_VALUE, "mesh.largest_size must be finite and positive.");
    if (p.mesh.smallest_size > p.mesh.largest_size) {
        die(EXIT_CONFIG_VALUE, "mesh.smallest_size is greater than mesh.largest_size.");
    }
#ifndef THREED
    // MMG2D needs a positive hmin when initializing or remeshing an unstructured mesh.
    const bool may_use_mmg2d = p.control.has_moving_mesh ||
        (!p.sim.is_restarting && (p.mesh.use_mmg_init || p.mesh.remeshing_option == 13));
    if (p.mesh.meshing_elem_shape == 0 && may_use_mmg2d && p.mesh.smallest_size == 0)
        die(EXIT_CONFIG_VALUE, "mesh.smallest_size must be positive in 2D when MMG2D can run.");
#endif

    if (!(p.mesh.min_quality >= 0 && p.mesh.min_quality <= 1))
        die(EXIT_CONFIG_VALUE, "mesh.min_quality must be between 0 and 1.");

#ifdef THREED
    // TetGen's radius-edge bound: no tetrahedron is below sqrt(6)/4 ~ 0.61, and as the bound nears 1
    // the refinement need not end. 0 or less leaves the quality switch off.
    if (!std::isfinite(p.mesh.max_ratio) || (p.mesh.max_ratio > 0 && p.mesh.max_ratio < 1.2))
        die(EXIT_CONFIG_VALUE, "mesh.max_ratio must be finite and either nonpositive (off) or >= 1.2.");
    // The TetGen quality request sets the maximum to 180 - 3*min_tet_angle.
    const double min_tet_angle = p.mesh.min_tet_angle;
    if (!std::isfinite(min_tet_angle) ||
        (p.mesh.max_ratio > 0 && (min_tet_angle < 0 || min_tet_angle >= 45)))
        die(EXIT_CONFIG_VALUE, "mesh.min_tet_angle must be finite and must be in [0, 45) when mesh.max_ratio > 0.");
#else
    // Triangle's refinement ends in practice for angle bounds up to 34 degrees. 0 or less leaves
    // the quality switch off.
    if (!std::isfinite(p.mesh.min_angle) || p.mesh.min_angle > 34)
        die(EXIT_CONFIG_VALUE, "mesh.min_angle must be finite and at most 34 degrees.");
#endif

    if (!(p.mesh.mmg_hausd_factor > 0 && std::isfinite(p.mesh.mmg_hausd_factor)))
        die(EXIT_CONFIG_VALUE, "mesh.mmg_hausd_factor must be finite and positive.");

    // factor^NDIMS scales TetGen's target volume up; below 1 TetGen would mesh finer than MMG's target.
    if (!(p.mesh.mmg_init_coarsening_factor >= 1 && std::isfinite(p.mesh.mmg_init_coarsening_factor)))
        die(EXIT_CONFIG_VALUE, "mesh.mmg_init_coarsening_factor must be finite and >= 1.");

    if (!(p.mesh.mmg_metric_refine_coeff >= 0 && std::isfinite(p.mesh.mmg_metric_refine_coeff))) {
        // 1 + coeff*plstrain divides the target volume: it must stay positive.
        die_error(EXIT_CONFIG_VALUE,
                  "mesh.mmg_metric_refine_coeff must be finite and non-negative "
                     "(0 disables plastic-strain refinement).");
    }
    if (p.mesh.mmg_metric_phi_coeff < 0) {
        die_error(EXIT_CONFIG_VALUE, "mesh.mmg_metric_phi_coeff must be non-negative.");
    }
    if (p.mesh.mmg_metric_refine_phi && p.mesh.mmg_metric_phi_coeff == 0)
        std::cerr << "Warning: mesh.mmg_metric_refine_phi with mmg_metric_phi_coeff = 0 has no effect.\n";
    if (p.mesh.mmg_remesh_phi_trigger && !p.mesh.mmg_metric_refine_phi)
        die(EXIT_CONFIG_VALUE, "mesh.mmg_remesh_phi_trigger needs mesh.mmg_metric_refine_phi = yes: the "
            "remesh it fires refines through the melt target.");
    if (p.mesh.mmg_metric_phi_sealed && !p.mesh.mmg_metric_refine_phi)
        die(EXIT_CONFIG_VALUE, "mesh.mmg_metric_phi_sealed needs mesh.mmg_metric_refine_phi = yes.");
    if (p.mesh.mmg_remesh_phi_trigger && (!p.control.has_moving_mesh || p.mesh.meshing_elem_shape != 0))
        die(EXIT_CONFIG_VALUE, "mesh.mmg_remesh_phi_trigger needs control.has_moving_mesh = yes and "
            "mesh.meshing_elem_shape = 0: only an MMG remesh refines to the melt.");
    if (p.mesh.mmg_remesh_phi_buffer <= 0)
        die(EXIT_CONFIG_VALUE, "mesh.mmg_remesh_phi_buffer must be > 0.");

    // ratio < 1 puts MMG's floor below the trigger: a just-remeshed element re-triggers at once.
    if (!(p.mesh.mmg_remesh_defensive_tiny_ratio >= 1.0 &&
          std::isfinite(p.mesh.mmg_remesh_defensive_tiny_ratio)))
        die(EXIT_CONFIG_VALUE, "mesh.mmg_remesh_defensive_tiny_ratio must be finite and >= 1 "
            "(1 = MMG builds at the trigger; larger = a wider gap above it).");

    // MMG needs hmin < hmax: cap the ratio just under largest_size/smallest_size. 1e-9 clears the
    // round-off of mmg_adapt's pow() products (~1e-16) and changes no size that matters. Equal
    // sizes cap it at 1 - 1e-9 < 1, so the >= 1 check must stay above this cap.
    if (p.mesh.meshing_elem_shape == 0 &&
        p.mesh.smallest_size * p.mesh.mmg_remesh_defensive_tiny_ratio >= p.mesh.largest_size) {
        const double cap = (1 - 1e-9) * p.mesh.largest_size / p.mesh.smallest_size;
        std::cerr << "Warning: mesh.mmg_remesh_defensive_tiny_ratio = "
                  << p.mesh.mmg_remesh_defensive_tiny_ratio << " puts MMG's size floor "
                  << "(smallest_size x ratio) at or above largest_size; capped just below "
                  << "largest_size / smallest_size = " << p.mesh.largest_size / p.mesh.smallest_size
                  << ". MMG builds closer to the tiny-element trigger: expect frequent "
                  << "tiny-element remeshes unless smallest_size < largest_size / ratio.\n";
        p.mesh.mmg_remesh_defensive_tiny_ratio = cap;
    }

    if (!(p.mesh.mmg_remesh_defensive_quality_ratio >= 1.0 &&
          std::isfinite(p.mesh.mmg_remesh_defensive_quality_ratio))) {
        // ratio < 1 can leave a below-trigger element frozen, re-triggering at every remesh.
        die_error(EXIT_CONFIG_VALUE,
                  "mesh.mmg_remesh_defensive_quality_ratio must be finite and >= 1 (1 = repair only below the trigger).");
    }

    // Quality <= 1, so near a product of 1 R1 frees almost every element at every remesh.
    // Threshold 0.9, heuristic; written 0.875 because 0.6 * 1.5 rounds below 0.9.
    if (p.mesh.meshing_elem_shape == 0 &&
        p.mesh.min_quality * p.mesh.mmg_remesh_defensive_quality_ratio >= 0.875) {
        std::cerr << "Warning: mesh.min_quality * mesh.mmg_remesh_defensive_quality_ratio "
                     ">= 0.875: at every remesh the MMG freeze unfreezes every element of quality "
                     "below that product (all of them at >= 1) for MMG to repair, and an element "
                     "MMG rebuilds is re-interpolated; the remesh log's 'R1 repair "
                     "(low-quality/tiny)' count gives their number, tiny elements included.\n";
    }

    if (!(p.mesh.mmg_remesh_size_recovery_ratio == 0.0 ||
          (p.mesh.mmg_remesh_size_recovery_ratio > 1.0 && std::isfinite(p.mesh.mmg_remesh_size_recovery_ratio)))) {
        // ratio <= 1 frees elements on the gradation envelope itself, at every remesh.
        die_error(EXIT_CONFIG_VALUE, "mesh.mmg_remesh_size_recovery_ratio must be 0 (off) or a finite value > 1.");
    }

    if (p.mesh.mmg_size_trigger_frac < 0.0) {
        die_error(EXIT_CONFIG_VALUE, "mesh.mmg_size_trigger_frac must be >= 0 (0 = off).");
    }
    if (p.mesh.mmg_size_trigger_holdoff_yr < 0.0) {
        die_error(EXIT_CONFIG_VALUE, "mesh.mmg_size_trigger_holdoff_yr must be >= 0.");
    }
    if ((p.mesh.mmg_size_trigger_frac > 0.0 || p.mesh.mmg_metric_refine_phi)   // R9 splits on this ratio too
        && p.mesh.mmg_size_trigger_ratio < 1.5) {
        // Below ~1.5 the trigger sits inside MMG's own output scatter + hgrad slack: a fresh
        // remesh re-crosses the threshold immediately and the trigger saws (remesh storm).
        die_error(EXIT_CONFIG_VALUE, "mesh.mmg_size_trigger_ratio must be >= 1.5 (it sets the metric-size "
                  "trigger and R9's melt split under mmg_metric_refine_phi); got ",
                  p.mesh.mmg_size_trigger_ratio, ".");
    }
    if (p.mesh.mmg_dc_nodes < 0.0) {
        die_error(EXIT_CONFIG_VALUE, "mesh.mmg_dc_nodes must be >= 0 (0 = off).");
    }
    if (p.mesh.mmg_dc_nodes > 0.0) {
        if (!p.control.is_compaction_flow()) {
            die_error(EXIT_CONFIG_VALUE, "mesh.mmg_dc_nodes refines on the compaction-flow compaction length; it "
                      "requires control.porosity_evolution_option = 3.");
        }
        if (p.mesh.mmg_dc_nodes < 3.0)
            std::cerr << "Warning: mesh.mmg_dc_nodes = " << p.mesh.mmg_dc_nodes
                      << " is below the delta_c-legality floor of 3 (Connolly & Podladchikov "
                         "2007; see the .compaction res_dc_h_min column) -- the refinement will maintain "
                         "an under-resolved mesh.\n";
        if (p.mesh.mmg_size_trigger_frac <= 0.0)
            std::cerr << "Warning: mesh.mmg_dc_nodes is set but mesh.mmg_size_trigger_frac is 0: "
                         "legality erosion between remeshes will NOT fire a remesh, so the "
                         "delta_c refinement acts only at quality/distortion-triggered remeshes. "
                         "Arm mmg_size_trigger_frac (e.g. 0.002) for active maintenance.\n";
        const double hmin_mmg = std::pow(p.mesh.smallest_size, 1.0 / NDIMS) * p.mesh.resolution;
        if (p.mesh.mmg_dc_min_size > 0.0 && p.mesh.mmg_dc_min_size < hmin_mmg) {
            die_error(EXIT_CONFIG_VALUE, "mesh.mmg_dc_min_size = ", p.mesh.mmg_dc_min_size,
                      " is below MMG's hmin = smallest_size^(1/NDIMS)*resolution = ", hmin_mmg,
                      " -- such a target is silently unreachable (MMG clips it) and the size trigger would "
                      "fire forever. Raise mmg_dc_min_size or lower mesh.smallest_size.");
        }
    }
    if (p.mesh.mmg_dc_min_size < 0.0) {
        die_error(EXIT_CONFIG_VALUE, "mesh.mmg_dc_min_size must be >= 0 (0 = 2x MMG hmin).");
    }
    if (p.mesh.mmg_dc_max_nelem < 0.0) {
        die_error(EXIT_CONFIG_VALUE, "mesh.mmg_dc_max_nelem must be >= 0 (0 = 3x the base metric's "
                  "predicted element count).");
    }

    if (!(p.mesh.remesh_deborah_min > 0 &&
          p.mesh.remesh_deborah_min < p.mesh.remesh_deborah_max &&
          std::isfinite(p.mesh.remesh_deborah_max))) {
        die(EXIT_CONFIG_VALUE, "mesh.remesh_deborah_min must be positive and less than a finite mesh.remesh_deborah_max.");
    }

    //
    // monitor
    //
    {
        if (p.monitor.step_interval < 1) {
            die(EXIT_CONFIG_VALUE, "monitor.step_interval must be >= 1.");
        }
        if (p.monitor.num_points < 0) {
            die(EXIT_CONFIG_VALUE, "monitor.num_points must be >= 0.");
        }

        // 2D: points_y supplies z when points_z is not given
        get_points(vm, "monitor", p.monitor.num_points,
                   p.monitor.points_x, p.monitor.points_y, p.monitor.points_z, [&]() {
            return vm.str("monitor.points_z") == "[]" && vm.str("monitor.points_y") != "[]" ?
                   "points_y" : "points_z";
        });

        if (p.monitor.enabled && p.monitor.num_points <= 0) {
            die(EXIT_CONFIG_VALUE, "monitor.enabled=true requires monitor.num_points > 0.");
        }

        p.monitor.points_scale_to_m = points_to_metres(p.monitor.points_unit, p.monitor.num_points,
                                                       p.monitor.points_x, p.monitor.points_y,
                                                       p.monitor.points_z);
        if (p.monitor.points_scale_to_m == 0) {
            die(EXIT_CONFIG_VALUE, "monitor.points_unit must be one of mm, cm, m, km.");
        }

        const std::string point_type = vm.str("monitor.point_type");
        if (point_type == "particle")
            p.monitor.point_type = monitor_point_particle;
        else if (point_type == "grid")
            p.monitor.point_type = monitor_point_grid;
        else
            die(EXIT_CONFIG_VALUE, "monitor.point_type must be particle or grid.");

        const std::string remesh_output = vm.str("monitor.remesh_output");
        if (remesh_output == "before")
            p.monitor.remesh_output = monitor_remesh_before;
        else if (remesh_output == "both")
            p.monitor.remesh_output = monitor_remesh_both;
        else
            die(EXIT_CONFIG_VALUE, "monitor.remesh_output must be before or both.");

        const bool any_monitor_output =
            p.monitor.output_coord ||
            p.monitor.output_velocity ||
            p.monitor.output_force ||
            p.monitor.output_temperature ||
            p.monitor.output_pore_pressure ||
            p.monitor.output_bcflag ||
            p.monitor.output_stress ||
            p.monitor.output_strain ||
            p.monitor.output_strain_rate ||
            p.monitor.output_plastic_strain ||
            p.monitor.output_plastic_strain_rate ||
            p.monitor.output_radiogenic_source ||
            p.monitor.output_density ||
            p.monitor.output_mesh_quality ||
            p.monitor.output_viscosity ||
            p.monitor.output_material ||
            p.monitor.output_dynamic_friction ||
            p.monitor.output_state_variable;

        if (p.monitor.enabled && !any_monitor_output) {
            die(EXIT_CONFIG_VALUE, "monitor.enabled=true requires at least one monitor.output_* = true.");
        }
    }

    switch (p.mesh.remeshing_option) {
    case 0: case 1: case 12: case 13:
        break;
    default:
        die(EXIT_CONFIG_VALUE, "mesh.remeshing_option must be 0, 1, 12 or 13 (see --help).");
    }
#ifdef THREED
    // optimize_mesh (3D MMG) has no flatten_x0_corner case.
    if (p.mesh.remeshing_option == 12 && p.mesh.meshing_elem_shape == 0)
        die(EXIT_UNSUPPORTED_DIM, "mesh.remeshing_option = 12 is not available in 3D on an "
            "unstructured mesh (mesh.meshing_elem_shape = 0).");
#endif


    //
    // bc
    //
    {
        read_side_bcs(vm, p);
        BC &bc = p.bc;
        // The support carries a free normal. An integer code becomes 0, which frees every
        // component; letters must give the normal as f, and keep their tangents.
        auto free_supported_velocity = [&bc, &p](int i, bool &enabled, const char *support,
                                                 const char *key) {
            if (!enabled) return;
            if (p.control.gravity == 0) {
                enabled = false;
                std::cerr << "Warning: no gravity, " << support << " is turned off.\n";
                return;
            }
            const std::string &text = bc.vbc_text[i];
            if (!text.empty()) {
                if (text[0] != 'f')
                    die_error(EXIT_CONFIG_VALUE, "bc.vbc_", side_name[i], " = ", text, ": ", support,
                              " (", key, ", on by default) carries the ", side_name[i],
                              " normal; give it as f, or set ", key, " = no.");
                return;
            }
            int &code = bc.*side_vbc_code[i];
            if (code == 0) return;
            code = 0;
            std::cerr << "Warning: " << support << " is turned on, setting bc.vbc_"
                      << side_name[i] << " to 0.\n";
        };
        free_supported_velocity(iboundz0, bc.has_winkler_foundation, "Winkler foundation",
                                "bc.has_winkler_foundation");
        free_supported_velocity(iboundz1, bc.has_water_loading, "water loading", "bc.has_water_loading");

        // A side-wall or z code that sets no component is refused: it left the side free
        // without the support code 0 gives.
        for (int i=iboundx0; i<=iboundy1; ++i) {
#ifndef THREED
            if (i == iboundy0 || i == iboundy1) continue;  // 2D has no y walls
#endif
            if (!bc.vbc_text[i].empty()) continue;
            const int code = bc.*side_vbc_code[i];
            bool sets_something = code >= 0 && code <= 7;
#ifndef THREED
            sets_something = sets_something && code != 5 && code != 7;
#endif
            if (sets_something) continue;
            die_error(EXIT_CONFIG_VALUE, "bc.vbc_", side_name[i], " = ", code, " sets no velocity "
                      "component. Use 0 for a free side with lithostatic support, another code ",
                      (NDIMS == 3 ? "from 1 to 7" : "from 1, 2, 3, 4 and 6"),
                      ", or one letter per component; 11 and 13 are for the n boundaries.");
        }
        if (bc.vbc_z0 < 0 || bc.vbc_z1 < 0) {
            die(EXIT_CONFIG_VALUE, "bc.vbc_z0 and bc.vbc_z1 cannot be negative.");
        }
        const int max_z_code = NDIMS == 2 ? 4 : 3;
        for (int i=iboundz0; i<=iboundz1; ++i) {
            const int code = bc.*side_vbc_code[i];
            if (code <= max_z_code || (i == iboundz1 && code == 8)) continue;
            const std::string msg = std::string("bc.vbc_") + side_name[i] + " is not "
                                  + (NDIMS == 2 ? "0, 1, 2, 3, or 4" : "0, 1, 2, or 3")
                                  + (i == iboundz1 ? ", or 8 (rigid platen)." : ".");
            die(EXIT_CONFIG_VALUE, msg.c_str());
        }
        for (int i=iboundn0; i<=iboundn3; ++i) {
            if (!bc.vbc_text[i].empty()) continue;
            const int code = bc.*side_vbc_code[i];
            if (code == 1 || code == 3 || code == 11 || code == 13) continue;
            const std::string msg = std::string("bc.vbc_") + side_name[i] + " is not 1, 3, 11, or 13.";
            die(EXIT_CONFIG_VALUE, msg.c_str());
        }

        convert_bc_codes(p);
        check_stress_bcs(p);
        print_bc_table(p);
    }

    // The fluid and the permeability law, read before the control block: its compaction-flow checks use them.
    {
        if (p.mat.nmat < 1)
            die(EXIT_CONFIG_VALUE, "mat.num_materials must be greater than 0.");
        const char *nmat_key = "mat.num_materials";
        get_numbers(vm, "mat.hydraulic_perm", p.mat.hydraulic_perm, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.fluid_rho0", p.mat.fluid_rho0, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.fluid_heat_capacity", p.mat.fluid_heat_capacity, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.fluid_alpha", p.mat.fluid_alpha, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.fluid_bulk_modulus", p.mat.fluid_bulk_modulus, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.fluid_visc", p.mat.fluid_visc, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.permeability_exponent", p.mat.permeability_exponent, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.percolation_threshold", p.mat.percolation_threshold, p.mat.nmat, nmat_key, true);
        for (double exponent : p.mat.permeability_exponent)
            if (!(exponent > 0 && std::isfinite(exponent)))
                die(EXIT_CONFIG_VALUE, "mat.permeability_exponent must be positive and finite.");
        const int k_law = p.mat.permeability_evolution_option;
        if (k_law < 0 || k_law > 3)
            die(EXIT_CONFIG_VALUE, "mat.permeability_evolution_option must be 0, 1, 2 or 3.");
        if ((k_law == 3) != p.control.is_compaction_flow())
            die(EXIT_CONFIG_VALUE, "mat.permeability_evolution_option = 3 is the compaction-flow permeability law: "
                "control.porosity_evolution_option = 3 requires it, and it requires compaction flow. The fluid lists "
                "(mat.fluid_rho0, fluid_visc, ...) default to water.");
        // Compaction flow reads entry 0 of each fluid list (compaction_flow.hpp). A melt blob (the mixture
        // density, the Winkler anchor in ic.cxx) reads that of fluid_rho0.
        const char* one_fluid_mode = p.control.is_compaction_flow() ? "compaction flow" : "ic.has_porosity_blob";
        auto one_value = [&](const char* key, const double_vec& v) {
            if (std::any_of(v.begin(), v.end(), [&v](double x) { return !(x == v[0]); }))
                die_error(EXIT_CONFIG_VALUE, key, " takes one value for all materials under ", one_fluid_mode,
                          "; got '", vm.str(key), "'.");
        };
        if (p.control.is_compaction_flow() || p.ic.has_porosity_blob)
            one_value("mat.fluid_rho0", p.mat.fluid_rho0);
        if (p.control.is_compaction_flow()) {
            one_value("mat.fluid_bulk_modulus", p.mat.fluid_bulk_modulus);
            one_value("mat.fluid_visc", p.mat.fluid_visc);
            one_value("mat.fluid_heat_capacity", p.mat.fluid_heat_capacity);
            one_value("mat.hydraulic_perm", p.mat.hydraulic_perm);
            one_value("mat.permeability_exponent", p.mat.permeability_exponent);
            one_value("mat.percolation_threshold", p.mat.percolation_threshold);
            // hydraulic_perm is k_ref, the permeability at phi_ref = mat.permeability_reference_porosity (#157):
            // k = k_ref*((phi - phi_c)/(phi_ref - phi_c))^n = k0*max(phi - phi_c, 0)^n, with k0 derived here once.
            {
                double_vec phi_ref;
                if (read_numbers(vm.str("mat.permeability_reference_porosity"), phi_ref, 0) == 0)
                    die(EXIT_CONFIG_VALUE, "Compaction flow requires mat.permeability_reference_porosity, the porosity "
                        "at which mat.hydraulic_perm is the permeability.");
                get_numbers(vm, "mat.permeability_reference_porosity", phi_ref, p.mat.nmat, nmat_key, true);
                one_value("mat.permeability_reference_porosity", phi_ref);
                const double phi_c = p.mat.percolation_threshold[0];
                if (!(phi_ref[0] > phi_c && phi_ref[0] < 1))
                    die(EXIT_CONFIG_VALUE, "Under compaction flow mat.permeability_reference_porosity must lie above "
                        "mat.percolation_threshold and below 1.");
                p.mat.compaction_perm0 = p.mat.hydraulic_perm[0] /
                    std::pow(phi_ref[0] - phi_c, p.mat.permeability_exponent[0]);
            }
        }
    }

    //
    // control
    //
    {
        // Parsed first: the control checks below read it.
        {
            const std::string str = vm.str("fluid_source.melting_law");
            if (str == "off")       p.bc.melting_law = cf_melting_off;
            else if (str == "katz") p.bc.melting_law = cf_melting_katz;
            else {
                die_error(EXIT_CONFIG_VALUE, "fluid_source.melting_law must be 'off' or 'katz', not '",
                          str, "'");
            }
        }
        if ( p.control.dt_fraction < 0 || p.control.dt_fraction > 1 ) {
            die(EXIT_CONFIG_VALUE, "control.dt_fraction must be between 0 and 1.");
        }
        if (p.control.hydraulic_dt_multiplier < 1 ||
            (p.control.hydraulic_dt_multiplier > 1 && !p.control.has_hydraulic_diffusion))
            die(EXIT_CONFIG_VALUE, "control.hydraulic_dt_multiplier must be at least 1 and requires hydraulic diffusion above 1.");
        if (p.control.hydraulic_dt_multiplier > 1 && p.control.fixed_dt != 0.0)
            die(EXIT_CONFIG_VALUE, "control.hydraulic_dt_multiplier above 1 requires control.fixed_dt=0.");
        if ( p.control.damping_factor < 0 || p.control.damping_factor > 1 ) {
            die(EXIT_CONFIG_VALUE, "control.damping_factor must be between 0 and 1.");
        }
        if ( p.control.nmd_stab_modulus < 0 || p.control.nmd_stab_deadband < 0 ) {
            die(EXIT_CONFIG_VALUE, "control.nmd_stab_modulus and control.nmd_stab_deadband must be >= 0.");
        }
        if ( p.control.nmd_stab_modulus > 0 && p.control.nmd_stab_modulus < 1.0 ) {
            // RATIO mode: K_hg(e) = value * bulkm(e), so the locking-risk bound holds per element.
            // Known limit: no lower-bound warning, unlike absolute mode. On low-K benchmarks (K =
            // 1e7-2e8) the 0.01 default gives K_hg below the driver-stress bound: a silent no-op.
            if ( p.control.nmd_stab_modulus > 0.1 )
                std::cerr << "Warning: control.nmd_stab_modulus = " << p.control.nmd_stab_modulus
                          << " (ratio mode, < 1) is > 0.1 of the bulk modulus -- the sub-patch "
                          << "penalty approaches the physical bulk stiffness and risks "
                          << "re-introducing volumetric locking.\n";
        }
        else if ( p.control.nmd_stab_modulus >= 1.0 ) {
            // ABSOLUTE mode [Pa]. The 1.0 mode boundary cannot collide: no physical
            // modulus is < 1 Pa and no sane stiffness ratio is >= 1.
            // Local get_numbers copy: p.mat.bulk_modulus fills late in validate_parameters.
            double_vec bulkm_local;
            get_numbers(vm, "mat.bulk_modulus", bulkm_local, p.mat.nmat, "mat.num_materials", true);
            double min_bulkm = *std::min_element(bulkm_local.begin(), bulkm_local.end());
            if ( p.control.nmd_stab_modulus > 0.1 * min_bulkm )
                std::cerr << "Warning: control.nmd_stab_modulus = " << p.control.nmd_stab_modulus
                          << " is > 10% of the smallest mat.bulk_modulus (" << min_bulkm
                          << ") -- the sub-patch penalty approaches the physical bulk stiffness "
                          << "and risks re-introducing volumetric locking.\n";
            if ( p.control.nmd_stab_modulus < 1e-4 * min_bulkm )
                std::cerr << "Warning: control.nmd_stab_modulus = " << p.control.nmd_stab_modulus
                          << " Pa (absolute mode) is < 1e-4 of the smallest mat.bulk_modulus -- "
                          << "far below the 20-100x driver-stress lower bound, an effective "
                          << "no-op. Did you mean ratio mode (a value < 1, e.g. 0.01)?\n";
        }
        if ( !(p.control.highpass_damping_rate >= 0 && std::isfinite(p.control.highpass_damping_rate)) ) {
            die(EXIT_CONFIG_VALUE, "control.highpass_damping_rate must be finite and nonnegative.");
        }
        if ( !(p.control.highpass_averaging_time >= 0 && std::isfinite(p.control.highpass_averaging_time)) ) {
            die(EXIT_CONFIG_VALUE, "control.highpass_averaging_time must be finite and nonnegative.");
        }
        if ( p.control.has_highpass_damping ) {
#ifdef ACC
            die(EXIT_CONFIG_VALUE, "control.has_highpass_damping is not implemented for GPU builds.");
#endif
            if ( p.control.highpass_averaging_time == 0 ) {
                die(EXIT_CONFIG_VALUE, "control.has_highpass_damping needs control.highpass_averaging_time > 0:\n"
                    "the averaging time decides which motion is damped (see its help).");
            }
            if ( !p.control.is_quasi_static ) {
                die(EXIT_CONFIG_VALUE, "control.has_highpass_damping needs control.is_quasi_static = yes:\n"
                    "with true inertia the waves it removes are physical.");
            }
            if ( p.control.has_PT ) {
                die(EXIT_CONFIG_VALUE, "control.has_highpass_damping is not supported with control.has_PT:\n"
                    "the pseudo-transient iterations exclude artificial damping.");
            }
        }
        // ref_pressure() is 'acc routine seq' and cannot reject an option itself; it
        // returns 0. Keep this range in step with its branches and the help above.
        if (p.control.ref_pressure_option < 0 || p.control.ref_pressure_option > 4) {
            die_error(EXIT_CONFIG_VALUE, "control.ref_pressure_option must be 0, 1, 2, 3, or 4 (got ",
                      p.control.ref_pressure_option, ").");
        }
        if (p.control.iterative_return_mapping_option != 0 &&
            p.control.iterative_return_mapping_option != 1) {
            die(EXIT_CONFIG_VALUE,
                "control.iterative_return_mapping_option must be 0 or 1.");
        }
        if (p.control.rsf_slip_rate_projection_option !=
                rsf_slip_rate_projection_maximum_shear &&
            p.control.rsf_slip_rate_projection_option !=
                rsf_slip_rate_projection_total_strain_rate) {
            die(EXIT_CONFIG_VALUE,
                "control.rsf_slip_rate_projection_option must be 0 or 1.");
        }
        if (!std::isfinite(p.control.rsf_dtheta_max) ||
            p.control.rsf_dtheta_max < 0 ||
            p.control.rsf_dtheta_max >= 2) {
            die(EXIT_CONFIG_VALUE,
                "control.rsf_dtheta_max must be finite and in [0, 2).");
        }
        if ( p.control.vbc_fallback <= 0 ) {
            die_error(EXIT_CONFIG_VALUE, "control.vbc_fallback must be > 0 (it floors max_vbc_val, which "
                      "divides dt and the pseudo mass).");
        }
        if ( p.control.strain_inert_vbc_fallback < 0 ) {
            die_error(EXIT_CONFIG_VALUE, "control.strain_inert_vbc_fallback must be >= 0 (0 = disabled).");
        }
        if ( p.control.strain_inert_vbc_fallback > 0 && p.control.strain_inert_vbc_fallback <= p.control.vbc_fallback ) {
            die_error(EXIT_CONFIG_VALUE, "control.strain_inert_vbc_fallback must exceed "
                      "control.vbc_fallback (a floor at or below the general velocity floor has no effect).");
        }
        if ( p.control.strain_inert_vbc_fallback > 0 && p.control.strain_inert <= 0 ) {
            std::cerr << "Warning: control.strain_inert_vbc_fallback is ignored when "
                      << "control.strain_inert == 0 (it scopes to the strain_inert mass scaling).\n";
        }
        if ( p.control.strain_inert < 0 || p.control.xReyn < 0 ) {
            die_error(EXIT_CONFIG_VALUE, "control.strain_inert and control.xReyn must be >= 0 (0 = "
                      "disabled).");
        }
        if ( p.control.dt_collapse_factor != 0 && !(p.control.dt_collapse_factor > 1) )
            die(EXIT_CONFIG_VALUE, "control.dt_collapse_factor must be 0 (off) or > 1.");
        if ( !(p.control.compaction_checkerboard_warn >= 0) || !(p.control.compaction_checkerboard_stop >= 0) )
            die(EXIT_CONFIG_VALUE, "control.compaction_checkerboard_warn and control.compaction_checkerboard_stop must be "
                "0 (off) or > 0.");
        if ( !p.control.is_compaction_flow() &&
             p.control.compaction_checkerboard_stop > 0.0 )
            die(EXIT_CONFIG_VALUE, "control.compaction_checkerboard_stop needs control.porosity_evolution_option = 3: it reads "
                "the compaction flow .compaction column res_cb_rms.");
            p.control.compaction_checkerboard_warn = 0.0;
        if ( p.control.strain_inert > 0 && p.control.use_global_velocity_scaling ) {
            std::cerr << "Warning: control.strain_inert is ignored when "
                      << "control.use_global_velocity_scaling is on -- the global-velocity "
                      << "path uses inertial_scaling only (see MassScaling in geometry.hpp).\n";
        }
        if ( p.control.is_compaction_flow() &&
             p.control.has_PT ) {
            die_error(EXIT_CONFIG_VALUE, "control.porosity_evolution_option = 3 cannot be combined with "
                      "control.has_PT (the compaction-flow chain runs in the explicit step only, which the PT "
                      "step replaces).");
        }
        if ( !p.control.is_compaction_flow() &&
             p.bc.gaussian_rate != 0.0 ) {
            die_error(EXIT_CONFIG_VALUE, "fluid_source.gaussian_rate requires control.porosity_evolution_option = 3 (the "
                      "source's porosity/pf plumbing lives in the compaction-flow update).");
        }
        if ( p.bc.melting_law != cf_melting_off &&
             !p.control.is_compaction_flow() ) {
            die_error(EXIT_CONFIG_VALUE, "fluid_source.melting_law requires control.porosity_evolution_option = 3 (it is a "
                      "source in the compaction-flow porosity/pf update).");
        }
        if ( p.control.is_compaction_flow() &&
             p.control.has_hydraulic_diffusion ) {
            // Two pore-pressure systems: compaction-flow evolves fluid_pressure, the Biot path the nodal ppressure
            // that feeds elastic_effective(). Both would double-count pore pressure in the stress
            // update.
            die_error(EXIT_CONFIG_VALUE, "control.porosity_evolution_option = 3 and control.has_hydraulic_diffusion "
                      "cannot be both true (independent pore-pressure systems; pf would be double-counted "
                      "in the stress update).");
        }
        // porosity_blob_radius does nothing without the Gaussian profile (the default solitary-wave
        // shape takes its width from delta_c): say so instead of ignoring the cfg.
        if ( p.ic.has_porosity_blob && !p.ic.porosity_blob_gaussian
             && !vm.defaulted("ic.porosity_blob_radius") )
            std::cout << "Note: ic.porosity_blob_radius is only read by the GAUSSIAN profile "
                      << "(ic.porosity_blob_gaussian = yes); the default solitary-wave blob's "
                      << "width is set by the compaction length delta_c -- the radius "
                      << "value is ignored.\n";
        // The lateral seed breaks the x-uniformity of the 1-D column; the radial blob does not
        // read it.
        if ( p.ic.has_porosity_blob && p.ic.porosity_blob_perturb != 0.0 && !p.ic.porosity_blob_1d_column )
            std::cout << "Note: ic.porosity_blob_perturb is only read by the 1-D column seed "
                      << "(ic.porosity_blob_1d_column = yes); the radial blob is already "
                      << "laterally structured -- the perturbation value is ignored.\n";
        if ( p.ic.has_porosity_blob && p.ic.porosity_blob_perturb == 0.0
             && !vm.defaulted("ic.porosity_blob_perturb_modes") )
            std::cout << "Note: ic.porosity_blob_perturb_modes does nothing while "
                      << "ic.porosity_blob_perturb = 0 (the lateral seed is off).\n";
        // ic.cxx sums N modes per horizontal direction (NDIMS-1 of them) and normalizes by
        // sqrt(N*n_horiz), so the peak modulation is eps*sqrt(N*n_horiz), sqrt(2) larger in 3D.
        // Beyond 1 the anomaly changes sign and the perturbed band has holes in it.
        if ( p.ic.has_porosity_blob && p.ic.porosity_blob_1d_column && p.ic.porosity_blob_perturb != 0.0 ) {
            if (p.ic.porosity_blob_perturb_modes < 1) {
                die_error(EXIT_CONFIG_VALUE, "ic.porosity_blob_perturb_modes must be >= 1 when "
                          "ic.porosity_blob_perturb is nonzero.");
            }
            const int n_horiz = NDIMS - 1;
            const double nmode = (double)p.ic.porosity_blob_perturb_modes * n_horiz;
            const double peak = std::fabs(p.ic.porosity_blob_perturb) * std::sqrt(nmode);
            if (peak >= 1.0)
                std::cout << "Warning: ic.porosity_blob_perturb * sqrt(modes*" << n_horiz << ") = "
                          << peak << " >= 1; the lateral seed can invert the sign of the band "
                          << "anomaly (porosity deficits below the background). Reduce "
                          << "porosity_blob_perturb below " << 1.0 / std::sqrt(nmode)
                          << " to keep it a perturbation.\n";
            // The seed is a continuum field at fixed physical wavelengths: two resolutions see the
            // same one only while the shortest mode L/N is resolved (~4 elements per wavelength).
            // Compare against the resolution target: h = sqrt(2*area) runs ~1.76x it in 2D.
            const double lam_min = std::min(p.mesh.xlength,
                                            (NDIMS == 3) ? p.mesh.ylength : p.mesh.xlength)
                                 / p.ic.porosity_blob_perturb_modes;
            if (lam_min < 4.0 * p.mesh.resolution)
                std::cout << "Warning: the shortest lateral seed mode is " << lam_min
                          << " m = " << lam_min / p.mesh.resolution << " x mesh.resolution; "
                          << "below ~4 the mode is not resolved and two resolutions no longer "
                          << "sample the same continuum seed. Reduce "
                          << "ic.porosity_blob_perturb_modes or refine.\n";
        }
        // Retired options: these Param fields have no po binding, so set them unconditionally (no
        // uninitialized bools on compaction flow-off runs). Their warnings are in the compaction-flow block below.
        p.control.compaction_ps_from_ref = !p.control.compaction_yp_pair;
        p.control.compaction_divq_smooth = true;
        // The facet gate defaults to on where it applies: a threshold with the floor below it
        // (mmg_dc_nodes needs phi_min > phi_c). An explicit yes is checked in the compaction-flow block.
        if ( vm.defaulted("control.compaction_facet_gate") ) {
            p.control.compaction_facet_gate = p.control.is_compaction_flow()
                                   && cf_phi_c(p) > 0.0
                                   && p.mat.porosity_min < cf_phi_c(p);
            if ( p.control.compaction_facet_gate )
                std::cerr << "Note: control.compaction_facet_gate is on by default (percolation_threshold > 0). "
                          << "Runs of this cfg on binaries from before the default changed used the "
                          << "routed clip: set it to no to reproduce them.\n";
        }
        // The vapour floor is an ABSOLUTE-pressure law: under gravity pf carries the lithostat and a
        // liquid cannot hold tension (freezing shrinkage detonates the pair without it). Gravity-free
        // benchmarks read pf as a perturbation from 0, and the fs form has no void conversion.
        if ( vm.defaulted("mat.cavitation") ) {
            p.mat.cavitation = p.control.is_compaction_flow() && p.control.gravity > 0.0
                                   && !p.control.compaction_pair_fs_form;
            if ( p.mat.cavitation )
                std::cerr << "Note: mat.cavitation is on by default (compaction flow under gravity). "
                          << "Runs of this cfg on binaries from before the default changed had no vapour "
                          << "floor: set it to no to reproduce them.\n";
        }
        // The finite-strain void (G2) and the NMD mask (N2) default to on in a cavitating pair, N2
        // where the mixing it masks is on: validated together (rmf0-s2n2). G2 with the mixing and
        // no mask ran away (the warning below).
        if ( vm.defaulted("control.compaction_cavitation_finite_strain") ) {
            p.control.compaction_cavitation_finite_strain = p.mat.cavitation && p.control.compaction_yp_pair;
            if ( p.control.compaction_cavitation_finite_strain )
                std::cerr << "Note: control.compaction_cavitation_finite_strain is on by default (a cavitating pair). Runs "
                          << "of this cfg on binaries from before the default changed kept the small-strain "
                          << "void: set it to no to reproduce them.\n";
        }
        if ( vm.defaulted("control.compaction_cavitation_nmd_exclude") ) {
            p.control.compaction_cavitation_nmd_exclude = p.mat.cavitation && p.control.compaction_yp_pair
                                               && p.control.is_using_mixed_stress;
            if ( p.control.compaction_cavitation_nmd_exclude )
                std::cerr << "Note: control.compaction_cavitation_nmd_exclude is on by default (a cavitating pair with "
                          << "mixed stress). Runs of this cfg on binaries from before the default changed "
                          << "averaged the voided elements too: set it to no to reproduce them.\n";
        }
        else if ( p.control.compaction_cavitation_finite_strain && p.control.is_using_mixed_stress
                  && !p.control.compaction_cavitation_nmd_exclude )
            std::cerr << "Warning: control.compaction_cavitation_finite_strain with mixed stress but without "
                      << "control.compaction_cavitation_nmd_exclude ran away 57 kyr before the run with neither "
                      << "(rm-evp-f0, rmf0-s2g2).\n";

        {
            const std::string str = vm.str("control.compaction_pressure_solver");
            if (str == "picard")        p.control.compaction_pressure_solver = cf_pf_picard;
            else if (str == "anderson") p.control.compaction_pressure_solver = cf_pf_anderson;
            else {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_pressure_solver must be 'picard' or 'anderson', not '", str,
                          "'");
            }
        }

        if ( p.control.is_compaction_flow() ) {
            // McKenzie compaction length at the background phi0: delta_c = sqrt(zeta*k/eta_f), with
            // zeta = r_zeta*eta_s*phi^-m_visc and k = perm0*max(phi - phi_c, 0)^n_perm; the mesh
            // must resolve it. eta_s and delta_c come from cf_background_eta_s and
            // cf_delta_c_bg (compaction_flow.hpp), as in background_compaction_length.
            // Range-check phi_c BEFORE the phi0 guards below read it, so an out-of-range
            // value reports itself instead of surfacing as a confusing seeder error.
            if ( cf_phi_c(p) < 0.0
                 || cf_phi_c(p) >= p.mat.porosity_max ) {
                die_error(EXIT_CONFIG_VALUE, "mat.percolation_threshold must be in [0, mat.porosity_max); got ",
                          cf_phi_c(p), " (porosity_max = ", p.mat.porosity_max,
                          "). At or above the upper clamp no element can ever percolate and the Darcy flux "
                          "is identically zero.");
            }
            // Frame cap (F2): pair-only, and the pore-collapse cap must sit above it or the whole
            // domain parks on the compression yield surface. p.mat.frame_yield fills late
            // in validate_parameters, so read a local copy (the biot_coeff precedent).
            {
                double_vec fy_local;
                get_numbers(vm, "mat.frame_yield", fy_local, p.mat.nmat, "mat.num_materials", true);
                double fy_max = 0.0;
                for (std::size_t m = 0; m < fy_local.size(); ++m) {
                    if ( fy_local[m] < 0.0 ) {
                        die_error(EXIT_CONFIG_VALUE, "mat.frame_yield[", m, "] must be >= 0 (0 = off); "
                                  "got ", fy_local[m], ".");
                    }
                    fy_max = std::max(fy_max, fy_local[m]);
                }
                if ( fy_max > 0.0 && !p.control.compaction_yp_pair ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.frame_yield > 0 requires control.compaction_yp_pair = yes "
                              "(the frame cap lives in the pair's solid row; the legacy relaxation path "
                              "has no threshold form).");
                }
                if ( fy_max > 0.0 && p.mat.has_bulk_yield && p.mat.pore_collapse_yield > 0.0
                     && p.mat.pore_collapse_yield < fy_max ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.pore_collapse_yield (", p.mat.pore_collapse_yield,
                              ") must be >= max mat.frame_yield (", fy_max, "): a pore-collapse cap "
                              "below the frame yield puts every held element on the compression yield "
                              "surface.");
                }
            }
            if ( p.control.compaction_facet_gate ) {
                if ( cf_phi_c(p) <= 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "control.compaction_facet_gate requires mat.percolation_threshold > 0 "
                              "(there is no gate at phi_c = 0).");
                }
                // at phi_min >= phi_c the gate floor is phi_min, above phi_c
                // DEV(open, 2026-11-26): the phi-row mask now holds every gated element, so this check (and its
                //   bar on mmg_dc_nodes) may be unneeded; untested (commit "fix: key every facet-gate rule on
                //   the damaged gate floor").
                if ( p.mat.porosity_min >= cf_phi_c(p) ) {
                    die_error(EXIT_CONFIG_VALUE, "control.compaction_facet_gate requires mat.porosity_min < "
                              "mat.percolation_threshold (so it cannot run with mesh.mmg_dc_nodes, which "
                              "needs the reverse).");
                }
            }
            if ( p.mat.damage_strain_scale < 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "mat.damage_strain_scale must be >= 0 (0 = off); got ",
                          p.mat.damage_strain_scale, ".");
            }
            if ( p.mat.damage_strain_scale > 0.0 ) {
                if ( cf_phi_c(p) <= 0.0 ) {
                    std::cerr << "Error: mat.damage_strain_scale requires mat.percolation_threshold > 0 "
                              << "(damage lowers the percolation threshold; there is none).\n";
                    die(EXIT_CONFIG_VALUE);
                }
                if ( p.mat.percolation_threshold_damaged < 0.0
                     || p.mat.percolation_threshold_damaged >= cf_phi_c(p) ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.percolation_threshold_damaged must be in [0, "
                              "mat.percolation_threshold = ", cf_phi_c(p), "); got ",
                              p.mat.percolation_threshold_damaged, ".");
                }
                if ( p.mat.damage_heal_time_in_yr <= 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.damage_heal_time_in_yr must be > 0; got ",
                              p.mat.damage_heal_time_in_yr, ".");
                }
            }
            // p.ic.porosity_blob_background_mat fills later in this function: validate a local copy.
            {
                std::string bs = vm.str("ic.porosity_blob_background_mat");
                bs.erase(std::remove_if(bs.begin(), bs.end(), ::isspace), bs.end());
                if (bs != "[]" && !bs.empty()) {
                    double_vec bg_local;
                    get_numbers(vm, "ic.porosity_blob_background_mat", bg_local, p.mat.nmat, "mat.num_materials", true);
                    for (std::size_t m = 0; m < bg_local.size(); ++m) {
                        const double b = bg_local[m];
                        if ( b < 0.0 || b >= p.mat.porosity_max ) {
                            die_error(EXIT_CONFIG_VALUE, "ic.porosity_blob_background_mat[", m, "] = ", b,
                                      " must be in [0, mat.porosity_max = ", p.mat.porosity_max, ").");
                        }
                    }
                }
            }

            const double phi0 = p.ic.porosity_blob_background;
            if ( phi0 <= 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.porosity_evolution_option = 3 requires ic.porosity_blob_background "
                          "> 0 (background porosity sets the compaction length); got ", phi0, ".");
            }
            // Both phi pins write their target unclamped every (sub)step and the transport clamp
            // pulls it back, so a target outside the bounds makes them fight and book equal and
            // opposite volumes.
            if ( (p.bc.fix_top_porosity || p.bc.fix_bottom_porosity)
                 && p.mat.porosity_min <= p.mat.porosity_max ) { // inverted range has its own error
                double_vec pin_targets(1, phi0);
                {
                    std::string bs = vm.str("ic.porosity_blob_background_mat");
                    bs.erase(std::remove_if(bs.begin(), bs.end(), ::isspace), bs.end());
                    if (bs != "[]" && !bs.empty())
                        get_numbers(vm, "ic.porosity_blob_background_mat", pin_targets, p.mat.nmat, "mat.num_materials", true);
                }
                for (std::size_t m = 0; m < pin_targets.size(); ++m)
                    if ( pin_targets[m] < p.mat.porosity_min || pin_targets[m] > p.mat.porosity_max ) {
                        die_error(EXIT_CONFIG_VALUE, "bc.fix_top_porosity / bc.fix_bottom_porosity pin phi "
                                  "to the background, but the pin target ", pin_targets[m],
                                  " is outside [mat.porosity_min = ", p.mat.porosity_min, ", mat.porosity_max "
                                  "= ", p.mat.porosity_max, "]. The pin writes it unclamped every (sub)step "
                                  "and the transport clamp pulls it back, so the two fight forever.");
                    }
                if ( p.bc.fix_top_porosity ) {
                    double lowest = pin_targets[0];
                    for (std::size_t m = 1; m < pin_targets.size(); ++m)
                        if (pin_targets[m] < lowest) lowest = pin_targets[m];
                    if ( lowest <= cf_phi_c(p) )
                        std::cerr << "Warning: bc.fix_top_porosity holds the free-surface band at "
                                  << lowest << " <= mat.percolation_threshold ("
                                  << cf_phi_c(p) << "), so k(phi0) = 0 there: the band "
                                  << "becomes an IMPERMEABLE LID, the one-way surface valve has nothing "
                                  << "to pass, and an arriving melt column ponds beneath it. Even above "
                                  << "the threshold the pin throttles the band to k(phi0). Watch .compaction "
                                  << "led_pinned_top and st_phi_max.\n";
                }
            }
            {   // The base and the fluid reference column, both decided by whether the fluid sinks.
                double_vec rho0_local;
                get_numbers(vm, "mat.rho0", rho0_local, p.mat.nmat, "mat.num_materials", true);
                const int mref_b = (p.mat.mattype_ref >= 0 && p.mat.mattype_ref < p.mat.nmat)
                                 ? p.mat.mattype_ref : 0;
                const bool sinks = cf_rho_f(p) > rho0_local[mref_b];
                // Mirrors drho_g_fb < 0 in compute_darcy_flux: the base influx is written after the
                // inflow valve, so a fluid denser than the matrix would drain through it.
                if ( p.bc.fix_bottom_porosity && p.control.gravity > 0.0 && sinks ) {
                    die_error(EXIT_CONFIG_VALUE, "bc.fix_bottom_porosity feeds a buoyant melt from below, "
                              "but mat.fluid_rho0 = ", cf_rho_f(p), " > rho0[mattype_ref] = ",
                              rho0_local[mref_b], ": its influx k/eta_f (rho_s - rho_f) g would drain the "
                              "base unvalved. Set bc.fix_bottom_porosity = no (a sealed no-flux base).");
                }
                else if ( sinks && p.control.gravity > 0.0 )
                    std::cerr << "Warning: mat.fluid_rho0 > rho0[mattype_ref] under gravity hangs the fluid reference "
                              << "column from the surface, above the lithostat at every depth (hydrostatic pf IC, "
                              << "free-surface pin and its drained datum, hf cap).\n";
            }
            // A background at or below the percolation threshold does not percolate: k(phi0) = 0
            // and delta_c_bg = 0. A legitimate setup, but two consumers need a finite delta_c_bg.
            if ( phi0 <= cf_phi_c(p) ) {
                // The solitary-wave seeder samples the profile at xi = distance/delta_c: at delta_c
                // = 0 the blob collapses to phi0 silently. The Gaussian option takes
                // ic.porosity_blob_radius instead.
                if ( p.ic.has_porosity_blob && !p.ic.porosity_blob_gaussian ) {
                    die_error(EXIT_CONFIG_VALUE, "ic.porosity_blob_background (", phi0, ") is at or below "
                              "mat.percolation_threshold (", cf_phi_c(p), "), so the "
                              "background does not percolate and the solitary-wave compaction length is 0 "
                              "-- the seeded blob would silently collapse to the background. Lower "
                              "mat.percolation_threshold below the background porosity, or set "
                              "ic.porosity_blob_gaussian = yes (its width comes from ic.porosity_blob_radius).");
                }
                // The decompaction sigmoid width lam = lambda*|drho|*g*delta_c_bg collapses to 0,
                // making the switch a Heaviside -- the same failure the drho guard below rejects.
                if ( p.mat.decompaction_weakening > 1.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.decompaction_weakening > 1 with ic.porosity_blob_background (",
                              phi0, ") at or below mat.percolation_threshold (", cf_phi_c(p),
                              ") -- the sigmoid width lam ~ delta_c_bg collapses to 0, making the "
                              "decompaction switch a Heaviside.");
                }
            }
            // Below that hard edge the degradation is continuous: delta_c_bg ~ max(phi0 - phi_c,
            // 0)^(n_perm/2) (phi_c = 0.028 at phi0 = 0.03 shrinks the seeded wave ~58x). The seeder
            // and the magmon banner assume k ~ phi^n with no threshold: report the shrink factor
            // and let the resolution warning below judge it.
            if ( cf_phi_c(p) > 0.0 && phi0 > cf_phi_c(p)
                 && p.ic.has_porosity_blob && !p.ic.porosity_blob_gaussian ) {
                const double shrink = std::pow(phi0 / (phi0 - cf_phi_c(p)),
                                               0.5 * cf_n_perm(p));
                std::cerr << "Warning: mat.percolation_threshold = " << cf_phi_c(p)
                          << " with ic.porosity_blob_background = " << phi0 << " shrinks the seeded "
                          << "solitary wave by " << shrink << "x -- the RK4 seed shape and the "
                          << "magmon speed printed below assume k ~ phi^n with no threshold and "
                          << "are quantitatively wrong here. Use ic.porosity_blob_gaussian = yes for "
                          << "a threshold-independent seed width.\n";
            }
            // A seed with peak porosity >= 1 is unphysical for any coupling, and the pair's
            // finite-phi0 eigenvalue quadrature is singular there ((1-phi0*x)^-2 weights).
            if ( p.ic.has_porosity_blob && phi0 + p.ic.porosity_blob_amplitude >= 1.0 ) {
                die_error(EXIT_CONFIG_VALUE, "ic.porosity_blob_background + ic.porosity_blob_amplitude must be < 1 "
                          "(peak porosity); got ", phi0 + p.ic.porosity_blob_amplitude, ".");
            }
            if ( cf_perm0(p) <= 0.0 || cf_eta_f(p) <= 0.0 || p.mat.compaction_viscosity_ratio <= 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.porosity_evolution_option = 3 requires positive mat.hydraulic_perm, "
                          "mat.fluid_visc and mat.compaction_viscosity_ratio.");
            }
            // m < 0 inverts zeta = r_zeta*eta*phi^-m into a porosity-stiffening law; m > n_perm
            // flips the sign of the exponent in delta_c ~ phi^((n_perm-m)/2) that the dc-legality
            // metric uses.
            if ( p.mat.compaction_viscosity_exponent < 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "mat.compaction_viscosity_exponent must be >= 0 (compaction viscosity zeta = "
                          "r_zeta*eta*phi^-m_visc; a negative exponent makes zeta INCREASE with porosity "
                          "-- porosity-stiffening, inverting the law); got ", p.mat.compaction_viscosity_exponent, ".");
            }
            if ( p.mat.compaction_viscosity_exponent > cf_n_perm(p) )
                std::cerr << "Warning: mat.compaction_viscosity_exponent (" << p.mat.compaction_viscosity_exponent << ") > "
                          << "mat.permeability_exponent (" << cf_n_perm(p) << "): delta_c ~ "
                          << "phi^((n_perm - m_visc)/2) then SHRINKS with porosity, so the "
                          << "dc-legality metric and mmg_dc_nodes refine the wrong band. "
                          << "No shipped cfg does this -- check the intent.\n";
            if ( p.control.compaction_substep_max < 0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_substep_max must be >= 0 (0 = auto, 1 = legacy, >1 = "
                          "capped); got ", p.control.compaction_substep_max, ".");
            }
            if ( p.control.compaction_weakened_viscosity_floor <= 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_weakened_viscosity_floor must be > 0 (a solver-stability floor on "
                          "the melt-weakened matrix viscosity; default 1e17). Got ", p.control.compaction_weakened_viscosity_floor,
                          ".");
            }
            if ( p.control.compaction_fixed_stress < 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_fixed_stress must be >= 0 (0 = off; contraction "
                          "window c >= 0.5); got ", p.control.compaction_fixed_stress, ".");
            }
            if ( p.control.compaction_fixed_stress > 0.0 && p.control.compaction_fixed_stress < 0.5 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_fixed_stress in (0, 0.5) is below the "
                          "Mikelic-Wheeler contraction threshold (L >= alpha^2/(2K)); use c >= 0.5 "
                          "(physical: 1). Got ", p.control.compaction_fixed_stress, ".");
            }
            if ( p.control.compaction_eigenstrain_max <= 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_eigenstrain_max must be > 0 (per-step eigenstrain clamp); "
                          "got ", p.control.compaction_eigenstrain_max, ".");
            }
            if ( p.control.compaction_pt_sweeps < 1 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_pt_sweeps must be >= 1 (1 = legacy single pass); got ",
                          p.control.compaction_pt_sweeps, ".");
            }
            if ( p.control.compaction_pt_relax <= 0.0 || p.control.compaction_pt_relax > 1.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_pt_relax must be in (0, 1]; got ", p.control.compaction_pt_relax,
                          ".");
            }
            if ( p.control.compaction_pt_tol < 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_pt_tol must be >= 0 (0 disables the warning and the "
                          "compaction_cfl_factor guard); got ", p.control.compaction_pt_tol, ".");
            }
            // Porosity bounds: a negative floor is unphysical, and an inverted [min, max] makes
            // every element out of bounds in the div(q) clip and the update_porosity clamp.
            if ( p.mat.porosity_min < 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "mat.porosity_min must be >= 0; got ", p.mat.porosity_min, ".");
            }
            if ( p.mat.porosity_min > p.mat.porosity_max ) {
                die_error(EXIT_CONFIG_VALUE, "mat.porosity_min (", p.mat.porosity_min, ") must not exceed "
                          "mat.porosity_max (", p.mat.porosity_max, ").");
            }
            // delta_c-legality refinement reads k(max(phi, porosity_min)) (remeshing.cxx
            // dc_elem), so a floor AT the percolation threshold gives k = 0 and silently
            // drops the drained band's constraint. Only the two armed together are a bug.
            if ( p.mesh.mmg_dc_nodes > 0.0
                 && p.mat.porosity_min <= cf_phi_c(p) ) {
                die_error(EXIT_CONFIG_VALUE, "mesh.mmg_dc_nodes requires mat.porosity_min > ",
                          cf_phi_c(p), " (mat.percolation_threshold, the permeability "
                          "percolation threshold): at or below it k(phi_min) = 0 and the delta_c metric "
                          "loses the drained band.");
            }
            // The same floor guard for compaction_undrained: its Biot modulus M = 1/S_pair diverges at the
            // phi floor like the pair storage.
            if ( p.control.compaction_undrained && p.mat.porosity_min <= 0.0
                 && vm.defaulted("mat.porosity_min") ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_undrained with mat.porosity_min left at its default 0 "
                          "-- the undrained Biot modulus M = 1/(phi*beta_f) diverges as phi -> 0; set a "
                          "positive transport floor.");
            }
            if ( p.bc.surface_extrusion ) {
                if ( p.bc.fix_top_porosity )
                    std::cerr << "Warning: bc.fix_top_porosity with bc.surface_extrusion. The "
                              << "extrusion keeps each growing top element's melt VOLUME across the surface move "
                              << "(the deposit is melt-free), and the pin undoes exactly that, so it acts "
                              << "as a melt SOURCE here and part of what it manufactures is re-erupted into "
                              << "permanent solid deposit. The .compaction led_pinned_top column measures the "
                              << "cost per run; a negative value is fabricated melt.\n";
                if ( !p.control.has_moving_mesh ) {
                    die_error(EXIT_CONFIG_VALUE, "bc.surface_extrusion needs surface_processes "
                              "every step; control.has_moving_mesh = no skips it (the erupted melt would "
                              "accumulate unconverted).");
                }
                const int mx = p.mat.mattype_extrusive >= 0 ? p.mat.mattype_extrusive : p.mat.mattype_sediment;
                if ( mx < 0 || mx >= p.mat.nmat ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.mattype_extrusive (", p.mat.mattype_extrusive,
                              ") must name a material in [0, num_materials).");
                }
                if ( p.mat.extrusion_spread < 0.0 || p.mat.extrusion_spread > 1.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.extrusion_spread must be in [0, 1] (a per-sweep "
                              "fraction; above 1 the smoothing overshoots and can go negative).");
                }
                if ( p.mat.extrusion_spread_sweeps < 1 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.extrusion_spread_sweeps must be >= 1.");
                }
                if ( p.mat.extrusion_latent_heat < 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.extrusion_latent_heat must be >= 0.");
                }
                if ( p.mat.extrusion_temperature == 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.extrusion_temperature = 0 K is not a deposit "
                              "temperature; use a positive value, or a negative one to inherit the host "
                              "element's T.");
                }
                // has_thermal_diffusion gates conduction and every heat source; only melt-borne
                // advection is exempt. The eruption heat is a source, so it stays gated.
                if ( (p.mat.extrusion_latent_heat != 0.0 || p.mat.extrusion_temperature >= 0.0)
                     && !p.control.has_thermal_diffusion ) {
                    die_error(EXIT_CONFIG_VALUE, "the extrusion heat terms need "
                              "control.has_thermal_diffusion = yes. That flag gates conduction and every "
                              "heat source; with it off the deposit heat would be injected into a field "
                              "nothing else drives, and before tmass was built under compaction flow it was "
                              "discarded outright while the .compaction heat_extruded column still reported it.");
                }
            }
            if ( p.control.compaction_pair_fs_form && p.mat.cavitation ) {
                // The fs identity divides the fluid row by S_f + a (a = (1 + r_b/g)/K), which scales
                // the increment relative to the sweep iterate, not the level: the void conversion
                // S_eff*(pf - floor) would under-book cavitation onset by a*(pf0 - floor). Not derived.
                die_error(EXIT_CONFIG_VALUE, "mat.cavitation is not implemented for "
                          "control.compaction_pair_fs_form (void conversion of the fixed-stress identity row not "
                          "derived).");
            }
            if ( p.control.compaction_pair_fs_form && !p.control.compaction_yp_pair ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_pair_fs_form is a form of the PAIR's fluid row and "
                          "requires control.compaction_yp_pair.");
            }
            if ( p.control.compaction_yp_pair ) {
                // The pair storage S_pair = phi*beta_f is unfloored by design and sits in three
                // denominators of the pair kernel, so porosity_min = 0 permits S_pair -> 0, a hard
                // NaN. The registered default errors; an explicit 0 (cfgs whose phi stays positive)
                // runs with a warning. Under fluid_source.melting_law freezing may take phi below the
                // floor, so every storage site floors at max(porosity_min, CF_PHI_EPS).
                if ( p.mat.porosity_min <= 0.0 ) {
                    if ( vm.defaulted("mat.porosity_min") ) {
                        die_error(EXIT_CONFIG_VALUE, "control.compaction_yp_pair with mat.porosity_min left at its "
                                  "default 0 -- the pair storage S_pair = phi*beta_f is unfloored and "
                                  "divides three kernel terms; set a positive transport floor (shipped "
                                  "pair cfgs use 0.005-0.015), or write porosity_min = 0.0 explicitly to "
                                  "accept the NaN hazard on a run whose phi provably stays positive.");
                    }
                    std::cerr << "Warning: control.compaction_yp_pair with an EXPLICIT mat.porosity_min = "
                              << p.mat.porosity_min << " -- S_pair = phi*beta_f has no floor (1e-8 under "
                              << "fluid_source.melting_law); "
                              << "if transport drives phi to 0 anywhere the run NaNs (Tier-2 "
                              << "R2-13).\n";
                }
                // A pair cfg that leaves compaction_pt_sweeps at its default gets the production value 3;
                // an explicit sweeps < 2 errors below (the one-pass IMEX of the pair is
                // supercritical).
                if ( p.control.compaction_pt_sweeps < 2 && vm.defaulted("control.compaction_pt_sweeps") ) {
                    p.control.compaction_pt_sweeps = 3;
                    std::cout << "Note: control.compaction_yp_pair auto-set control.compaction_pt_sweeps = 3 "
                              << "(pair prerequisite; set it explicitly to override).\n";
                }
                if ( p.control.compaction_pt_sweeps < 2 ) {
                    die_error(EXIT_CONFIG_VALUE, "control.compaction_yp_pair requires control.compaction_pt_sweeps >= 2 (the "
                              "one-pass IMEX of the pair is supercritical; 3 recommended); got ",
                              p.control.compaction_pt_sweeps, ".");
                }
                // NOTE: p.mat.rheol_type is parsed from the string AFTER validate_parameters
                // runs -- check the raw option here.
                const std::string rheol_str = vm.str("mat.rheology_type");
                if ( rheol_str != "maxwell" && rheol_str != "elasto-visco-plastic" ) {
                    die_error(EXIT_CONFIG_VALUE, "control.compaction_yp_pair supports rheology_type = maxwell or "
                              "elasto-visco-plastic (the pair owns the visco-elastic volumetric law; "
                              "plasticity keeps its own volumetric physics on top).");
                }
                if ( p.control.compaction_fixed_stress > 0.0 || p.control.compaction_undrained ) {
                    die_error(EXIT_CONFIG_VALUE, "control.compaction_yp_pair is mutually exclusive with "
                              "control.compaction_fixed_stress and control.compaction_undrained (v1; composability deferred "
                              "until the pair is validated).");
                }
                // The pair's intrinsic-solid writeback P_s = pf + P_e/(1-phi) is singular at phi =
                // 1, and melting may pass the transport bound porosity_max, so the pair requires
                // phi_max < 1. The pair storage (alpha - phi)*beta_s goes negative where phi >
                // alpha: phi_max must also stay below the smallest Biot alpha.
                {
                    // p.mat.biot_coeff fills later in validate_parameters (get_numbers below): read
                    // a local copy; the member vector is empty here.
                    double_vec biot_local;
                    get_numbers(vm, "mat.biot_coeff", biot_local, p.mat.nmat, "mat.num_materials", true);
                    double alpha_min = 1.0;
                    for (int m = 0; m < p.mat.nmat; ++m)
                        alpha_min = std::min(alpha_min, biot_local[m]);
                    if ( p.mat.porosity_max >= std::min(1.0, alpha_min) ) {
                        die_error(EXIT_CONFIG_VALUE, "control.compaction_yp_pair requires mat.porosity_max < min(1, "
                                  "mat.biot_coeff) (the intrinsic-solid writeback P_s = pf + P_e/(1-phi) "
                                  "is singular at phi = 1, the pair storage (alpha-phi)*beta_s goes "
                                  "negative at phi > alpha, and phi saturates AT porosity_max); got "
                                  "porosity_max = ", p.mat.porosity_max, ", min alpha = ", alpha_min, ".");
                    }
                }
            }
            // control.compaction_cfl_factor and compaction_pt_sweeps_max: below the pair block so compaction_pt_sweeps is final.
            if ( p.control.compaction_pt_sweeps_max < 0
                 || (p.control.compaction_pt_sweeps_max > 0 && (p.control.compaction_pt_sweeps_max < p.control.compaction_pt_sweeps
                                                     || p.control.compaction_pt_sweeps < 2 || p.control.compaction_pt_tol <= 0.0)) ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_pt_sweeps_max must be 0 (fixed count) or >= "
                          "compaction_pt_sweeps, with compaction_pt_sweeps >= 2 and compaction_pt_tol > 0; got ",
                          p.control.compaction_pt_sweeps_max, " with compaction_pt_sweeps ", p.control.compaction_pt_sweeps, ".");
            }
            // Anderson iterates the PAIR's sweep map (pf the only iterate, the solid row frozen) and
            // stops on compaction_pt_tol; the fs-form row reads the previous iterate inside the row.
            // With neither cap nothing bounds the BE substep (convergence and the explicit porosity step).
            if ( p.control.compaction_pressure_solver == cf_pf_anderson
                 && (!p.control.compaction_yp_pair || p.control.compaction_pt_tol <= 0.0 || p.control.compaction_pair_fs_form
                     || (p.control.compaction_aa_max_cfl == 0.0 && p.control.compaction_dphi_frac <= 0.0)) ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_pressure_solver = anderson requires control.compaction_yp_pair = yes, "
                          "compaction_pt_tol > 0, compaction_pair_fs_form = no, and compaction_aa_max_cfl > 0 or compaction_dphi_frac "
                          "> 0.");
            }
            if ( p.control.compaction_pressure_jump_rate < 0.0
                 || (p.control.compaction_pressure_jump_rate > 0.0 && (!p.control.compaction_yp_pair || p.control.compaction_pair_fs_form
                                                            || p.control.compaction_pressure_solver != cf_pf_anderson
                                                            || p.control.compaction_aa_maxit < 2)) )
                die(EXIT_CONFIG_VALUE, "control.compaction_pressure_jump_rate must be >= 0, and > 0 requires control.compaction_yp_pair = "
                    "yes, control.compaction_pair_fs_form = no, control.compaction_pressure_solver = anderson and control.compaction_aa_maxit >= 2 (2000 on "
                    "a 50-km layer: the term couples each element to its neighbours' increments; fixed sweeps "
                    "-- also Anderson's fallback -- leave that unconverged).");
            if ( p.control.compaction_cavitation_finite_strain && (!p.mat.cavitation || !p.control.compaction_yp_pair) ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_cavitation_finite_strain requires mat.cavitation "
                          "= yes and control.compaction_yp_pair = yes (the legacy row keeps the small-strain void).");
            }
            if ( p.control.compaction_cavitation_nmd_exclude
                 && (!p.mat.cavitation || !p.control.compaction_yp_pair || !p.control.is_using_mixed_stress) )
                die(EXIT_CONFIG_VALUE, "control.compaction_cavitation_nmd_exclude requires mat.cavitation = yes, "
                    "control.compaction_yp_pair = yes and control.is_using_mixed_stress = yes (it masks the voided "
                    "and dry tension-cutoff elements out of that averaging).");
            if ( p.control.compaction_aa_max_cfl < 0.0 || p.control.compaction_aa_maxit < 1 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_aa_max_cfl must be >= 0 (0 = no diffusion cap) and "
                          "control.compaction_aa_maxit >= 1; got ", p.control.compaction_aa_max_cfl, " and ", p.control.compaction_aa_maxit,
                          ".");
            }
            if ( p.control.compaction_cfl_factor < 1.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_cfl_factor must be >= 1 (it relaxes the pointwise "
                          "bound; tighten dt with control.dt_fraction); got ", p.control.compaction_cfl_factor, ".");
            }
            if ( p.control.compaction_cfl_factor > 8.0 )
                std::cerr << "Warning: control.compaction_cfl_factor = " << p.control.compaction_cfl_factor
                          << " is above 8, the largest factor run; the measured linear limit was "
                          << "9-28x (2D, compaction_yp_pair, 3 sweeps).\n";
            if ( p.control.compaction_cfl_factor > 1.0 && (p.control.compaction_pt_sweeps < 2 || p.control.compaction_pt_tol <= 0.0) )
                std::cerr << "Warning: control.compaction_cfl_factor = " << p.control.compaction_cfl_factor
                          << " runs UNGUARDED: the residual guard needs compaction_pt_sweeps > 1 and "
                          << "compaction_pt_tol > 0. Watch pf_min/pf_max and |divq|max in the .compaction log.\n";
            // Biot alpha under compaction-flow must be exactly 1: only the storage helpers honour a general
            // alpha. The pair kernel's closed form assumes a pf-independent P_e, the conjugate
            // exchange is 1/K (not alpha/K) and the Skempton seed stores alpha = 1 (ic.cxx).
            // Local read: p.mat.biot_coeff fills late.
            {
                double_vec biot_local;
                get_numbers(vm, "mat.biot_coeff", biot_local, p.mat.nmat, "mat.num_materials", true);
                for (int m = 0; m < p.mat.nmat; ++m) {
                    if ( biot_local[m] != 1.0 ) {
                        die_error(EXIT_CONFIG_VALUE, "compaction flow requires mat.biot_coeff = 1 exactly "
                                  "(material ", m, " has ", biot_local[m], "): the pair kernel and the "
                                  "conjugate exchange hard-code alpha = 1; "
                                  "only the storage would honour ", biot_local[m], " (a mixed-convention "
                                  "model).");
                    }
                }
                // alpha = 1 DECLARES incompressible grains: the pair storage drops the
                // grain term identically, so an explicitly-set grain modulus is ignored.
                if ( !vm.defaulted("mat.bulk_modulus_s") )
                    std::cout << "Note: mat.bulk_modulus_s is set but mat.biot_coeff = 1 "
                              << "declares incompressible grains -- compaction flow ignores it "
                              << "(grain_compressibility = 0).\n";
            }
            // The pair + NMD coupling is stable with compaction_solid_vel_state (it removes the
            // zeta-undamped accumulator); warn on the cure-off combination.
            if ( p.control.compaction_yp_pair && !p.control.compaction_solid_vel_state
                 && p.control.is_using_mixed_stress )
                std::cerr << "Warning: control.compaction_yp_pair with NMD stress mixing while "
                          << "control.compaction_solid_vel_state = no -- this detonates at ~8 kyr "
                          << "on the EVP+pair smoke (modeldb skipab-c). Re-enable "
                          << "compaction_solid_vel_state (the default) unless reproducing the "
                          << "pre-cure instability on purpose.\n";
            if ( p.mat.has_bulk_yield ) {
                if ( !p.control.compaction_yp_pair ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.has_bulk_yield requires control.compaction_yp_pair (the clamp "
                              "projects the pair's closed-form P_e; there is no P_e state to clamp on the "
                              "legacy pf_target path).");
                }
                // NOTE: p.mat.rheol_type is parsed AFTER validate_parameters -- check the string.
                if ( vm.str("mat.rheology_type") != "elasto-visco-plastic" ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.has_bulk_yield requires rheology_type = "
                              "elasto-visco-plastic (sigma_T comes from the plastic tensile strength "
                              "ten_max; bulk yield without shear plasticity is inconsistent).");
                }
                if ( p.mat.pore_collapse_yield < 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.pore_collapse_yield must be >= 0 (0 = no compression "
                              "cap); got ", p.mat.pore_collapse_yield, ".");
                }
            }
            if ( p.mat.decompaction_weakening < 1.0 ) {
                die_error(EXIT_CONFIG_VALUE, "mat.decompaction_weakening must be >= 1 (1 = off; the weakening "
                          "factor R); got ", p.mat.decompaction_weakening, ".");
            }
            if ( p.mat.decompaction_weakening > 1.0 ) {
                // The sigmoid width lam = lambda*|drho|*g*delta_c_bg stays positive for a denser
                // fluid, but drho == 0 makes lam 0: a Heaviside, never allowed
                // for this switch.
                double_vec rho0_local;
                get_numbers(vm, "mat.rho0", rho0_local, p.mat.nmat, "mat.num_materials", true);
                const int mref_d = (p.mat.mattype_ref >= 0 && p.mat.mattype_ref < p.mat.nmat)
                                 ? p.mat.mattype_ref : 0;
                if ( rho0_local[mref_d] == cf_rho_f(p) ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.decompaction_weakening > 1 with mat.fluid_rho0 equal to "
                              "the reference solid density -- the sigmoid width lam ~ |rho_s - rho_f| "
                              "collapses to 0, making the decompaction switch a Heaviside.");
                }
            }
            if ( p.mat.decompaction_weakening > 1.0 ) {
                if ( !p.control.compaction_yp_pair ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.decompaction_weakening requires control.compaction_yp_pair "
                              "(zeta_eff acts on the pair's effective pressure; there is no P_e state on "
                              "the legacy path).");
                }
                if ( p.control.compaction_dphi_frac <= 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.decompaction_weakening requires the porosity-rate "
                              "adaptive dt, control.compaction_dphi_frac > 0 (recommended 0.05) -- channelized div q "
                              "outruns the fixed pf CFL.");
                }
                if ( p.mat.decompaction_weakening_width <= 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.decompaction_weakening_width must be > 0 (the tanh width "
                              "IS the regularization); got ", p.mat.decompaction_weakening_width, ".");
                }
            }
            if ( p.control.compaction_dphi_frac < 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_dphi_frac must be >= 0 (0 = off); got ",
                          p.control.compaction_dphi_frac, ".");
            }
            if ( p.mat.dilatancy_porosity_coeff < 0.0 || p.mat.dilatancy_porosity_coeff > 0.1 ) {
                std::cerr << "Error: mat.dilatancy_porosity_coeff must be in [0, 0.1] (0 = off; "
                          << "physical D ~ 0.01, Hegyi D_cr ~ 0.012); got "
                          << p.mat.dilatancy_porosity_coeff << ".\n";
                die(EXIT_CONFIG_VALUE);
            }
            if ( p.mat.dilatancy_porosity_coeff > 0.0 ) {
                // Double-count guard: the MC dilation
                // angle and the C3 porosity source are both shear-induced dilation from the
                // same plastic increment. Latent today -- every such cfg sets dilation = [0].
                std::vector<double> dil0_local, dil1_local;
                get_numbers(vm, "mat.dilation_angle0", dil0_local, p.mat.nmat, "mat.num_materials", true);
                get_numbers(vm, "mat.dilation_angle1", dil1_local, p.mat.nmat, "mat.num_materials", true);
                for (int m = 0; m < p.mat.nmat; ++m) {
                    if ( dil0_local[m] != 0.0 || dil1_local[m] != 0.0 ) {
                        std::cerr << "Error: mat.dilatancy_porosity_coeff > 0 together with a nonzero "
                                  << "mat.dilation_angle0/1 (material " << m << ": "
                                  << dil0_local[m] << " / " << dil1_local[m] << " deg) "
                                  << "double-counts shear-induced dilation -- the MC flow rule "
                                  << "dilates the solid AND the C3 source creates porosity from "
                                  << "the same plastic increment. Set dilation_angle0/1 = [0] "
                                  << "(the compaction-flow convention) or mat.dilatancy_porosity_coeff = 0.\n";
                        die(EXIT_CONFIG_VALUE);
                    }
                }
                if ( p.control.compaction_dphi_frac <= 0.0 ) {
                    std::cerr << "Error: mat.dilatancy_porosity_coeff requires the porosity-rate "
                              << "adaptive dt, control.compaction_dphi_frac > 0 (recommended 0.05) -- the "
                              << "C3 v3 stability argument bounds the per-substep in-pair "
                              << "increment THROUGH that limiter (the demand rate is folded "
                              << "into it in compute_dt); with it off the suction is "
                              << "dt-unbounded.\n";
                    die(EXIT_CONFIG_VALUE);
                }
                if ( p.mat.dilatancy_porosity_coeff >= 1.0e-2 )
                    std::cerr << "WARNING: mat.dilatancy_porosity_coeff >= 1e-2 (~ the critical "
                              << "dilatancy D_cr ~ 0.012): under PERSISTENT yielding the v3 "
                              << "in-pair form still detonates eventually (28 kyr on the "
                              << "homogeneously-critical smoke cfg); intended regime is "
                              << "episodic (fault-valve) yielding. Monitor melt_plastic and "
                              << "vmax.\n";
                if ( !p.control.compaction_yp_pair )
                    std::cerr << "WARNING: mat.dilatancy_porosity_coeff without control.compaction_yp_pair uses "
                              << "the v2 relaxation-factored suction (no in-pair elastic "
                              << "push-back; stability envelope unmapped there) -- the "
                              << "validated C3 v3 form needs the pair.\n";
                // NOTE: p.mat.rheol_type is parsed AFTER validate_parameters -- check the string.
                const std::string rt = vm.str("mat.rheology_type");
                if ( rt != "elasto-visco-plastic" && rt != "elasto-plastic" ) {
                    std::cerr << "Error: mat.dilatancy_porosity_coeff requires a plastic rheology "
                              << "(elasto-visco-plastic or elasto-plastic) -- the source reads "
                              << "the shear plastic strain increment.\n";
                    die(EXIT_CONFIG_VALUE);
                }
                if ( p.mat.dilatancy_porosity_limit <= 0.0 || p.mat.dilatancy_porosity_limit > 1.0 ) {
                    std::cerr << "Error: mat.dilatancy_porosity_limit must be in (0, 1]; got "
                              << p.mat.dilatancy_porosity_limit << ".\n";
                    die(EXIT_CONFIG_VALUE);
                }
                if ( p.control.compaction_yp_pair && p.mat.decompaction_weakening > 1.0 )
                    std::cerr << "WARNING: dilatancy_porosity_coeff with decompaction_weakening > 1: the "
                              << "C3 v4 suction cancellation is exact only on the "
                              << "decompaction-OFF kernel branch; with weakening armed the "
                              << "exchange responds through g_eff and the cancellation is "
                              << "first-order (run-2 R2-9). The D-ladder / Lambda_dil "
                              << "calibration for this combination is Tier-2 pending.\n";
            }
            // Melt-borne heat transport is unconditional here. Each guard is armed on the
            // condition its own consumer runs under: cp_f multiplies q.grad T in the advection
            // term (compaction flow alone), k_f only enters MatProps::k, which is read by the
            // conduction operator.
            if ( cf_cp_f(p) <= 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "mat.fluid_heat_capacity must be > 0; got ", cf_cp_f(p),
                          ". It multiplies q.grad T in the melt-borne transport term, so 0 silently "
                          "disables the transport and a negative value inverts it.");
            }
            if ( p.control.has_thermal_diffusion && p.mat.fluid_conductivity <= 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "mat.fluid_conductivity must be > 0; got ", p.mat.fluid_conductivity,
                          " (it is the fluid conductivity in the mixture k).");
            }
            // Advection-only mode: no conduction operator. update_temperature adds the artificial
            // diffusivity v_T*h/2 (first-order upwind), and res_pe_fmax carries the advective Courant
            // number, not the cell Peclet. dt_tadv is the only thermal dt limit there.
            if ( !p.control.has_thermal_diffusion ) {
                // The radiogenic source is dropped by the same gate, but that is no error:
                // ic.radiogenic_heating_of_crust defaults to 1e-9, so every diffusion-off cfg would
                // fail. The warning names it.
                std::cerr << "Warning: control.has_thermal_diffusion = no with compaction flow -- "
                          << "melt-borne transport runs with no conduction operator. Centered "
                          << "advection with forward Euler is UNCONDITIONALLY unstable there, so "
                          << "an artificial diffusivity v_T*h/2 is added to stabilise it (making "
                          << "the scheme first-order-upwind equivalent, Pe_h = 2); the .compaction "
                          << "res_pe_fmax column carries the advective COURANT number in this mode "
                          << "instead of the cell Peclet; dt_tadv is the only thermal dt limit; "
                          << "the BOUNDZ1 row is now re-pinned to bc.surface_temperature every "
                          << "step, where the field used to stay at its IC; and the radiogenic "
                          << "source is not assembled either.\n";
            }
            if ( p.control.compaction_undrained && p.control.compaction_fixed_stress > 0.0 ) {
                die_error(EXIT_CONFIG_VALUE, "control.compaction_undrained and control.compaction_fixed_stress are mutually "
                          "exclusive (alternative canonical splits of the same coupling; enabling both "
                          "double-counts the mechanical-strain transfer).");
            }
            if ( p.bc.melting_law != cf_melting_off ) {
                if ( p.bc.melt_time_in_yr <= 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.melt_time_in_yr must be > 0; got ",
                              p.bc.melt_time_in_yr, ".");
                }
                if ( p.bc.freeze_time_in_yr <= 0.0 )
                    p.bc.freeze_time_in_yr = p.bc.melt_time_in_yr;          // default: one tau
                // The Katz depletion increment divides by 1 - phi (melting.cxx): transport stays
                // below 1.
                if ( p.mat.porosity_max >= 1.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.melting_law needs mat.porosity_max < 1; got ",
                              p.mat.porosity_max, ".");
                }
                if ( p.bc.melt_porosity_floor < 0.0 || p.bc.melt_porosity_floor >= 1.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.melt_porosity_floor must be in [0, 1); got ",
                              p.bc.melt_porosity_floor, ".");
                }
                if ( p.bc.melt_porosity_ceiling <= p.bc.melt_porosity_floor
                     || p.bc.melt_porosity_ceiling > 1.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.melt_porosity_ceiling must be in "
                              "(fluid_source.melt_porosity_floor = ", p.bc.melt_porosity_floor, ", 1]; got ",
                              p.bc.melt_porosity_ceiling, ".");
                }
                if ( p.bc.latent_heat < 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.latent_heat must be >= 0 [J/kg]; got ",
                              p.bc.latent_heat, ".");
                }
                // has_thermal_diffusion gates every heat SOURCE (the extrusion terms follow the
                // same rule below); the latent sink is one.
                if ( p.bc.latent_heat > 0.0 && !p.control.has_thermal_diffusion ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.latent_heat > 0 needs "
                              "control.has_thermal_diffusion = yes (that flag gates every heat source); L "
                              "= 0 runs katz athermal.");
                }
                if ( p.mat.nmat > 1 && vm.defaulted("mat.mattype_meltable") )
                    std::cerr << "Warning: fluid_source.melting_law with num_materials > 1 and "
                              << "mat.mattype_meltable left at its default 0: only "
                              << "material 0 melts.\n";
                if ( p.control.compaction_dphi_frac <= 0.0 )
                    std::cerr << "Warning: fluid_source.melting_law without control.compaction_dphi_frac > 0: "
                              << "the melting rate is NOT capped in the adaptive dt "
                              << "(recommended compaction_dphi_frac = 0.05).\n";
            }
            if ( p.bc.melting_law == cf_melting_katz ) {
                if ( p.mat.rock_melt_cpx_modal < 0.0 || p.mat.rock_melt_cpx_modal > 1.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.rock_melt_cpx_modal is a modal fraction in [0, 1]; "
                              "got ", p.mat.rock_melt_cpx_modal, ".");
                }
                if ( p.mat.rock_melt_water_wt < 0.0 || p.mat.rock_melt_freeze_dT < 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.rock_melt_water_wt (wt%) and mat.rock_melt_freeze_dT "
                              "(K) must be >= 0.");
                }
                if ( p.mat.mattype_solidified_melt < -1 || p.mat.mattype_solidified_melt >= p.mat.nmat ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.mattype_solidified_melt must be -1 (off) or a "
                              "material index in [0, num_materials-1]; got ", p.mat.mattype_solidified_melt,
                              ".");
                }
                if ( p.mat.mattype_solidified_melt >= 0 && !p.mat.rock_melt_depletion ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.mattype_solidified_melt needs "
                              "mat.rock_melt_depletion = yes (the solidified-melt markers are part of the "
                              "depletion bookkeeping).");
                }
                if ( p.mat.mattype_solidified_melt == p.mat.mattype_meltable
                     && p.mat.mattype_solidified_melt >= 0 )
                    std::cerr << "Warning: mat.mattype_solidified_melt equals mattype_meltable: "
                              << "solidified melt is booked as fertile peridotite (only its depletion "
                              << "differs).\n";
                if ( p.mat.rock_melt_solid_depletion >= 1.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "mat.rock_melt_solid_depletion must be < 1 (D = 1 is "
                              "fully extracted rock); got ", p.mat.rock_melt_solid_depletion, ".");
                }
            }
            if ( p.bc.gaussian_rate != 0.0 ) {
                if ( p.bc.gaussian_radius <= 0.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.gaussian_radius must be > 0 (Gaussian sigma as a "
                              "fraction of zlength); got ", p.bc.gaussian_radius, ".");
                }
                if ( p.bc.gaussian_end_in_yr <= p.bc.gaussian_start_in_yr ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.gaussian_end_in_yr must be > gaussian_start_in_yr (the "
                              "source window would be empty); got t0 = ", p.bc.gaussian_start_in_yr,
                              ", t1 = ", p.bc.gaussian_end_in_yr, ".");
                }
                if ( p.bc.gaussian_x < 0.0 || p.bc.gaussian_x > 1.0 ||
                     p.bc.gaussian_y < 0.0 || p.bc.gaussian_y > 1.0 ||
                     p.bc.gaussian_z < 0.0 || p.bc.gaussian_z > 1.0 ) {
                    die_error(EXIT_CONFIG_VALUE, "fluid_source.gaussian_{x,y,z} are DOMAIN FRACTIONS and "
                              "must be in [0, 1].");
                }
                if ( p.control.compaction_dphi_frac <= 0.0 )
                    std::cerr << "Warning: fluid_source.gaussian_rate without control.compaction_dphi_frac > 0: "
                              << "the source rate is NOT folded into the adaptive dt, so a "
                              << "strong source can overshoot phi within one (sub)step "
                              << "(recommended compaction_dphi_frac = 0.05).\n";
                if ( p.bc.gaussian_start_in_yr > 0.0 && p.control.compaction_dphi_frac > 0.0 )
                    std::cerr << "Note: fluid_source.gaussian_start_in_yr > 0 -- the compaction_dphi_frac dt cap "
                              << "sees the source onset only at the next slow-updates refresh "
                              << "(compute_dt cadence, ~10 steps), so the first steps after t0 "
                              << "run uncapped; keep the onset rate modest or ramp it.\n";
                if ( p.bc.gaussian_z > 0.9 )
                    std::cerr << "Warning: fluid_source.gaussian_z > 0.9 places the source "
                              << "in/near the free-surface band, where the top-row pf pin owns "
                              << "the fluid row -- the conjugate pf "
                              << "response will be partially overridden there.\n";
            }
            // Rheology-aware mode echo: incremental rheology in the default attractor mode is a
            // valid quasi-steady regime, but the pore fluid is trace-blind (it never sees dynamic
            // mean stress). Say so once at startup, with the two validated upgrades.
            if ( !p.control.compaction_yp_pair && p.control.compaction_ps_from_ref
                 && p.control.compaction_fixed_stress == 0.0 && !p.control.compaction_undrained ) {
                const std::string rt = vm.str("mat.rheology_type");
                if ( rt == "maxwell" || rt == "elasto-visco-plastic" || rt == "elasto-plastic" )
                    std::cout << "Note: compaction-flow attractor mode on an incremental rheology -- "
                              << "the pore fluid is blind to DYNAMIC mean stress ("
                              << "topographic loading); fine for quasi-steady flow. For dynamic "
                              << "coupling: compaction_fixed_stress = 1.0 (rate form) or "
                              << "compaction_yp_pair = yes (full pair).\n";
            }
            std::vector<double> eta_s_local;
            get_numbers(vm, "mat.visc_fixed", eta_s_local, p.mat.nmat, "mat.num_materials", true);
            const int mref = (p.mat.mattype_ref >= 0 && p.mat.mattype_ref < p.mat.nmat)
                           ? p.mat.mattype_ref : 0;
            // eta_s through the single-source priority rule (compaction_flow.hpp); argument form because
            // p.mat.visc_fixed fills later in validate_parameters.
            const double eta_s_bg = cf_background_eta_s(p.ic.porosity_blob_eta_s,
                                                         eta_s_local[mref], p.mat.visc_min);
            // Melt weakening + C_dev enter through the delta_c formula (cf_delta_c_bg), shared
            // with the RK4 seeder and background_compaction_length.
            const CfDeltaCBg dc = cf_delta_c_bg(p, eta_s_bg);
            const double eta_s = dc.eta_bg;
            // Warnings: (i) the RK4 seeder on a variable-viscosity run needs the explicit override,
            // or it seeds a wave sized for the wrong eta_s; (ii) where the melt-weakened viscosity
            // saturates at control.compaction_weakened_viscosity_floor below the seeded peak, the solver's zeta~(f) is
            // stiffer than the seed and the printed eigenvalue assume (test-solitary-wave.cfg: c
            // 37% high).
            if ( p.ic.has_porosity_blob && !p.ic.porosity_blob_gaussian
                 && p.ic.porosity_blob_eta_s <= 0.0 && eta_s_local[mref] <= 0.0
                 && p.mat.visc_min != p.mat.visc_max )
                std::cerr << "Warning: RK4 magmon seed on a variable-viscosity run with no "
                          << "ic.porosity_blob_eta_s and no mat.visc_fixed -- seeding at visc_min, "
                          << "which is only correct for an isoviscous run.\n";
            {
                const double phi_peak = phi0 + p.ic.porosity_blob_amplitude;
                const double eta_peak = eta_s_bg
                                      * std::exp(-p.mat.porosity_weakening * phi_peak);
                if ( p.ic.has_porosity_blob && eta_peak < p.control.compaction_weakened_viscosity_floor )
                    std::cerr << "Warning: the melt-weakened matrix viscosity saturates at "
                              << "control.compaction_weakened_viscosity_floor = " << p.control.compaction_weakened_viscosity_floor
                              << " Pa.s below the seeded peak phi = " << phi_peak
                              << " (unfloored eta there = " << eta_peak << ") -- the solver's "
                              << "zeta~(f) is stiffer than the seed and the printed eigenvalue "
                              << "assume. Raise the floor's headroom or lower the seed "
                              << "amplitude if the magmon speed matters.\n";
            }
            const double delta_c = dc.delta_c;
            const double cells_per_delta = delta_c / p.mesh.resolution;
            const double min_cells_per_delta = 3.0;
            // Print both conventions: the total-resistance length (banner, RK4 seeder, p*/lam
            // scales) and the bulk-only length of the .compaction dc_h columns and the mmg_dc_nodes
            // metric. They differ by sqrt((rz_m + C_dev)/rz_m).
            const double dc_bulk = (dc.rz_m > 0.0)
                                 ? delta_c * std::sqrt(dc.rz_m / (dc.rz_m + dc.c_dev)) : 0.0;
            std::cout << "  Compaction-flow compaction length (BULK-only convention, = what the "
                      << ".compaction dc_h columns and the mmg_dc_nodes metric measure) = "
                      << dc_bulk << " m.\n";
            std::cout << "  Compaction-flow compaction length delta_c = " << delta_c << " m ("
                      << cells_per_delta << " cells at resolution " << p.mesh.resolution
                      << " m; melt-weakened eta_bg = " << eta_s << " Pa.s).\n";
            if ( cells_per_delta < min_cells_per_delta ) {
                std::cerr << "Warning: compaction-flow compaction length delta_c = " << delta_c << " m is only "
                          << cells_per_delta << " cells wide (< " << min_cells_per_delta << "); the porosity "
                          << "wave is under-resolved. Refine mesh.resolution, or raise mat.hydraulic_perm / "
                          << "mat.compaction_viscosity_ratio, or lower mat.fluid_visc to enlarge delta_c.\n";
            }

            // Characteristic segregation velocity: the buoyancy-driven relative phase velocity
            // (v_f - v_s) at the background porosity. The Darcy flux balances the solid/fluid
            // density contrast against viscous drag (compute_darcy_flux convention, compaction_flow.cxx):
            //     q0 = (k(phi0)/eta_f) * delta_rho * g,   delta_rho = rho_s - rho_f,
            // and the relative (segregation) velocity is w0 = q0 / phi0. This sets the porosity-wave
            // transport speed; delta_c / w0 is the characteristic compaction time. rho0 is not parsed
            // until the mat block below, so read the reference material's solid density locally.
            std::vector<double> rho0_local;
            get_numbers(vm, "mat.rho0", rho0_local, p.mat.nmat, "mat.num_materials", true);
            const double rho_s    = rho0_local[mref];
            const double rho_f    = cf_rho_f(p);
            // Effective density contrast: the background pf attractor is the ref_pressure lithostat
            // (compute_compaction / compute_darcy_flux centering), so its gradient drives the
            // segregation, not the raw rho0. With ref_pressure_option 3 it carries the thermal
            // expansion rho0*(1 - alpha*(T-273K)), here at the mid-column geotherm temperature (on
            // a hot column e.g. 471 vs 600 kg/m^3 at 1573 K, alpha = 3e-5).
            double delta_rho = rho_s - rho_f;
            if ( p.control.ref_pressure_option == 3 ) {
                std::vector<double> alpha_local;
                get_numbers(vm, "mat.alpha", alpha_local, p.mat.nmat, "mat.num_materials", true);
                const double T_mid = 0.5 * (p.bc.surface_temperature + p.bc.mantle_temperature);
                delta_rho = rho_s * (1.0 - alpha_local[mref] * (T_mid - 273.0)) - rho_f;
            }
            const double q0 = (dc.perm / cf_eta_f(p)) * delta_rho * p.control.gravity;
            const double w0 = q0 / phi0;
            std::cout << "  Compaction-flow segregation velocity w0 = " << w0 << " m/s ("
                      << w0 * (365.25 * 24 * 3600 * 1e3) << " km/myr), Darcy flux q0 = " << q0 << " m/s"
                      << ", effective delta_rho = " << delta_rho << " kg/m^3.\n";
            if ( w0 != 0.0 )
                std::cout << "  Compaction-flow compaction time delta_c/w0 = "
                          << std::abs(delta_c / w0) / (365.25 * 24 * 3600) << " yr.\n";
            // Seeded solitary wave: print the theoretical phase speed. Legacy coupling: the
            // zeta~-weighted small-phi eigenvalue (2A+1 for n=3, constant zeta), right because its
            // pf_target anchors to the constant-density lithostat. Pair coupling: the YPC15
            // finite-phi0 eigenvalue in the lab frame (the seeded shape, and what the xcorr gates
            // measure).
            if ( p.ic.has_porosity_blob && p.ic.porosity_blob_amplitude > 0.0 && w0 != 0.0 ) {
                const double A = 1.0 + p.ic.porosity_blob_amplitude / phi0;
                const double rzf = dc.rz_m / (dc.rz_m + dc.c_dev);
                const bool pair_law = p.control.compaction_yp_pair;
                const double c = pair_law
                    ? cf_magmon_speed_pair(A, cf_n_perm(p), p.mat.compaction_viscosity_exponent, dc.aphi0,
                                            phi0, rzf)
                    : cf_magmon_speed(A, cf_n_perm(p), p.mat.compaction_viscosity_exponent, dc.aphi0, rzf);
                const double kmmyr = 365.25 * 24 * 3600 * 1e3;
                const bool column = p.ic.porosity_blob_1d_column;
                // Both eigenvalue helpers and the ic.cxx shape ODE are d = 1 theory: the d > 1 wave
                // has a (d-1)/r curvature term with no closed-form first integral (Simpson &
                // Spiegelman 2011, arXiv:1009.0297, Eq. 5). A radial blob (d = NDIMS) is slower at
                // the same amplitude, so c is an upper bound for it; the ratio c(d)/c(1) at n = 3,
                // m = 0 is bracketed below and falls with A (S&S Tables 1-4).
                // DEV(provisional, 2026-08-23): d_lo = 0.85 in 2D rests on b2d-viscous vs
                //   b2d-viscous-col only; transverse resolution not separated (doc/dev/compaction-flow.md).
                const double d_lo = (NDIMS == 2) ? 0.85 : 0.775;  // DES-measured 2-D / S&S Table 4 3-D
                const double d_hi = (NDIMS == 2) ? 0.91 : 0.81;   // S&S Tables 1-3, smallest published A
                // An exact target requires the exact eigenfunction AND an unperturbed seed; a
                // Gaussian is not one in EITHER geometry (ic.cxx samples the d = 1 RK4 table on
                // the radius, so "exact" is d = 1 only).
                const bool exact_seed = !p.ic.porosity_blob_gaussian && p.ic.porosity_blob_perturb == 0.0;
                std::cout << "  Compaction-flow solitary wave: A = " << A << ", seed = ";
                if ( column ) std::cout << "1-D column (d = 1)";
                else          std::cout << "radial blob (d = " << NDIMS << ")";
                std::cout << ", " << (p.ic.porosity_blob_gaussian ? "Gaussian" : "RK4 (d = 1 exact)")
                          << " profile.\n";
                // Keep the literal "predicted speed ... (X km/myr)" -- analysis/examples 19, 29
                // and 30 parse it out of the runlog and fail SILENTLY (no theory line) if it goes.
                std::cout << "    d = 1 column target: c = " << c
                          << " w0, predicted speed c*w0 = " << c * w0
                          << " m/s (" << c * w0 * kmmyr << " km/myr)"
                          << (pair_law ? ", YPC15 finite-phi0 pair law; 2A+1 = "
                                       : "; 2A+1 = ")
                          << 2.0 * A + 1.0 << " unweakened.\n";
                std::cout << "    d = " << NDIMS << " radial-blob target: no exact eigenvalue "
                          << "exists; AT THE SAME A expect " << d_lo << "-" << d_hi << " x that = "
                          << d_lo * c * w0 * kmmyr << "-" << d_hi * c * w0 * kmmyr
                          << " km/myr (S&S 2011 Tables 1-4"
                          << (NDIMS == 2 ? " + DES-measured" : "")
                          << "). The deficit grows with A, and a seed whose A decays reads "
                          << "lower still.\n";
                std::cout << "    THIS cfg seeds the " << (column ? "column" : "radial blob")
                          << ", so the d = 1 number "
                          << (column ? "IS its target" : "is an UPPER BOUND, not its target")
                          << (exact_seed ? ".\n" : ", and the seed is not an eigenfunction --"
                                                   " expect a relaxation transient first.\n");
            }
        }
        else {
            // compaction flow-only coupling knobs with control.porosity_evolution_option != 3. Every prerequisite
            // check above is inside the compaction-flow block, so without this branch such a cfg is accepted
            // silently. The Y&P pair is the one that is actively WRONG rather than merely inert:
            // update_stress zeroes the volumetric increment dv on every element the pair owns
            // (rheology.cxx, rh_maxwell and rh_evp), but the replacement volumetric law lives in
            // evolve_pore_pressure, which never runs -- the element mean stress would simply
            // freeze. The other four name physics stages (bulk yield, decompaction weakening,
            // plastic dilatancy) whose readers are all compaction flow-gated, so they do nothing at all.
            // Either way the cfg asked for something it will not get; say so instead of running.
            const char* orphan = nullptr;
            if      ( p.control.compaction_yp_pair )               orphan = "control.compaction_yp_pair";
            else if ( p.mat.has_bulk_yield )            orphan = "mat.has_bulk_yield";
            else if ( p.mat.decompaction_weakening != 1.0 ) orphan = "mat.decompaction_weakening";
            else if ( p.mat.dilatancy_porosity_coeff   != 0.0 )  orphan = "mat.dilatancy_porosity_coeff";
            else if ( p.mat.cavitation )            orphan = "mat.cavitation";
            else if ( p.control.compaction_cavitation_finite_strain ) orphan = "control.compaction_cavitation_finite_strain";
            else if ( p.control.compaction_cavitation_nmd_exclude ) orphan = "control.compaction_cavitation_nmd_exclude";
            else if ( p.control.compaction_pressure_jump_rate != 0.0 ) orphan = "control.compaction_pressure_jump_rate";
            else if ( p.mat.damage_strain_scale != 0.0 )     orphan = "mat.damage_strain_scale";
            else if ( p.control.compaction_facet_gate )            orphan = "control.compaction_facet_gate";
            else if ( p.bc.fix_bottom_porosity )        orphan = "bc.fix_bottom_porosity";
            else if ( p.bc.fix_top_porosity )           orphan = "bc.fix_top_porosity";
            else if ( p.bc.surface_extrusion )  orphan = "bc.surface_extrusion";
            else if ( p.mat.extrusion_latent_heat != 0.0 ) orphan = "mat.extrusion_latent_heat";
            else if ( p.mat.extrusion_spread != 0.0 )   orphan = "mat.extrusion_spread";
            else if ( p.mat.extrusion_temperature >= 0.0 ) orphan = "mat.extrusion_temperature";
            else if ( p.control.compaction_damp_solid_vel )    orphan = "control.compaction_damp_solid_vel";
            // compaction_solid_vel_state is NOT an orphan candidate: default ON, and inert
            // without compaction flow (the update_velocity conditional requires porosity_evolution_option = 3).
            if ( orphan ) {
                die_error(EXIT_CONFIG_VALUE, orphan, " requires control.porosity_evolution_option = 3 (it "
                          "configures the compaction-flow solid<->fluid coupling; with compaction flow off "
                          "evolve_pore_pressure never runs, so the volumetric law it owns is never "
                          "applied).");
            }
        }
    }

    //
    // ic
    //
    {
        if ( p.ic.weakzone_option == 5 ) {
            int n = p.ic.weakzone_num_segments;
            const char *nseg = "ic.weakzone_num_segments";
            get_numbers(vm, "ic.weakzone_segments_xcenter",     p.ic.weakzone_segments_xcenter,     n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_zcenter",     p.ic.weakzone_segments_zcenter,     n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_azimuth",     p.ic.weakzone_segments_azimuth,     n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_inclination", p.ic.weakzone_segments_inclination, n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_halfwidth",   p.ic.weakzone_segments_halfwidth,   n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_x_min",       p.ic.weakzone_segments_x_min,       n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_x_max",       p.ic.weakzone_segments_x_max,       n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_depth_min",   p.ic.weakzone_segments_depth_min,   n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_depth_max",   p.ic.weakzone_segments_depth_max,   n, nseg, true);
#ifdef THREED
            get_numbers(vm, "ic.weakzone_segments_ycenter",     p.ic.weakzone_segments_ycenter,     n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_y_min",       p.ic.weakzone_segments_y_min,       n, nseg, true);
            get_numbers(vm, "ic.weakzone_segments_y_max",       p.ic.weakzone_segments_y_max,       n, nseg, true);
#endif
        }

        if ( p.ic.mattype_option == 1) {
            if (p.ic.num_mattype_layers < 1) {
                die(EXIT_CONFIG_VALUE, "ic.num_mattype_layers must be >= 1.");
            }
            get_numbers(vm, "ic.layer_mattypes", p.ic.layer_mattypes, p.ic.num_mattype_layers, "ic.num_mattype_layers");
            get_numbers(vm, "ic.mattype_layer_depths", p.ic.mattype_layer_depths, p.ic.num_mattype_layers-1, "ic.num_mattype_layers - 1");
            // mattype_layer_depths must be already sorted
            if (! std::is_sorted(p.ic.mattype_layer_depths.begin(), p.ic.mattype_layer_depths.end())) {
                die_error(EXIT_CONFIG_VALUE,
                          "the content of ic.mattype_layer_depths is not ordered from"
                    " small to big values.");
            }
        }

        if (!vm.defaulted("ic.excess_pore_pressure")) {
            if (!vm.defaulted("ic.undrained_uniaxial_load"))
                die(EXIT_CONFIG_VALUE, "Specify only ic.undrained_uniaxial_load or ic.excess_pore_pressure.");
            p.ic.undrained_uniaxial_load = vm.as<double>("ic.excess_pore_pressure");
        }

        if (!std::isfinite(p.ic.hydrostatic_head))
            die(EXIT_CONFIG_VALUE, "ic.hydrostatic_head must be finite.");
        if (p.ic.temperature_option == 4 || p.ic.temperature_option == 5) {
            if (p.ic.temperature_option == 5 &&
                !(std::isfinite(p.bc.surface_temperature) && std::isfinite(p.bc.mantle_temperature)))
                die(EXIT_CONFIG_VALUE, "Linear conduction requires finite top and bottom temperatures.");
            const double base = p.ic.temperature_option == 4 ? p.ic.temperature_background :
                std::min(p.bc.surface_temperature, p.bc.mantle_temperature);
            const double values[] = {base,p.ic.temperature_anomaly_amplitude,
                p.ic.temperature_anomaly_xcenter,p.ic.temperature_anomaly_ycenter,p.ic.temperature_anomaly_zcenter,
                p.ic.temperature_anomaly_xwidth,p.ic.temperature_anomaly_ywidth,p.ic.temperature_anomaly_zwidth};
            for (double v : values)
                if (!std::isfinite(v)) die(EXIT_CONFIG_VALUE, "Gaussian temperature parameters must be finite.");
            if (!(base+std::min(0.0,p.ic.temperature_anomaly_amplitude) > 0 &&
                  p.ic.temperature_anomaly_xwidth > 0 && p.ic.temperature_anomaly_ywidth > 0 &&
                  p.ic.temperature_anomaly_zwidth > 0))
                die(EXIT_CONFIG_VALUE, "Gaussian temperature requires positive Kelvin values and scales.");
        }
        if (p.ic.initial_stress_option != 0 &&
            p.ic.initial_stress_option != 1) {
            die(EXIT_CONFIG_VALUE,
                "ic.initial_stress_option must be 0 or 1.");
        }
        get_numbers(vm, "ic.initial_stress", p.ic.initial_stress, NSTR, "one per stress component");
        if (p.ic.initial_stress_option == 1) {
            if (p.control.gravity != 0.0) {
                die(EXIT_CONFIG_VALUE,
                    "ic.initial_stress_option=1 prescribes an absolute stress "
                    "tensor and requires control.gravity=0.");
            }
            require_finite({&p.ic.initial_stress}, "ic.initial_stress must contain only finite values.");
        }

        if (p.ic.temperature_option == 3) {
            if (p.ic.radiogenic_heat_dome_width == 0) {
                die(EXIT_CONFIG_VALUE, "ic.radiogenic_heat_dome_width must be greater than 0 for ic.temperature_option=3.");
            }
        }

        // temperature_option 104 divides by zlength, and 0 would give a silent NaN field.
        // Unconditional because ref_pressure_option 3 divides by it too.
        if (p.mesh.zlength <= 0.0)
            die(EXIT_CONFIG_VALUE, "mesh.zlength must be greater than 0.");

        // A descending profile is what makes `bottom_temperature = max over nodes` (ic.cxx) equal
        // the basal value. Option 104 is the first option where an inverted gradient is one cfg line
        // away, and it would silently hand remeshing the SURFACE temperature as the mantle datum.
        if (p.ic.temperature_option == 104 && p.bc.mantle_temperature < p.bc.surface_temperature)
            die(EXIT_CONFIG_VALUE, "ic.temperature_option = 104 requires bc.mantle_temperature >= "
                                   "bc.surface_temperature (equal is legal: an isothermal box).");

        if (p.ic.has_initial_remeshing && p.mesh.meshing_elem_shape > 0) {
            die_error(EXIT_CONFIG_VALUE, "ic.has_initial_remeshing for inital mesh optimization is not for "
                      "regular mesh (meshing_elem_shape > 0).");
        }
        // A restart takes its temperatures from the checkpoint and reads none of the files.
        if (p.ic.temperature_option == 90 && ! p.sim.is_restarting)
            die(EXIT_CONFIG_VALUE, "ic.temperature_option 90 is retired: use 91, whose "
                "ic.Temp_filename holds one temperature per line, in the order of ic.Nodes_filename, "
                "without coordinates.");
    }

    //
    // marker
    //
    {

    }

    //
    // material properties
    //
    {
        const std::string str =
            vm.str("control.mass_scaling_reference_speed");
        if (str == std::string("shear"))
            p.control.mass_scaling_reference_speed =
                mass_scaling_speed_shear;
        else if (str == std::string("bulk"))
            p.control.mass_scaling_reference_speed =
                mass_scaling_speed_bulk;
        else {
            std::cerr
                << "Error: control.mass_scaling_reference_speed must be "
                   "'shear' or 'bulk', not '" << str << "'\n";
            die(EXIT_CONFIG_VALUE);
        }
    }

    {
        std::string str = vm.str("mat.rheology_type");
        if (str == std::string("elastic"))
            p.mat.rheol_type = MatProps::rh_elastic;
        else if (str == std::string("viscous"))
            p.mat.rheol_type = MatProps::rh_viscous;
        else if (str == std::string("maxwell"))
            p.mat.rheol_type = MatProps::rh_maxwell;
        else if (str == std::string("elasto-plastic"))
            p.mat.rheol_type = MatProps::rh_ep;
        else if (str == std::string("elasto-visco-plastic"))
            p.mat.rheol_type = MatProps::rh_evp;
        else if (str == std::string("elasto-plastic-rate-state-friction") ||
                 str == std::string("elasto-plastic-rsf"))
            p.mat.rheol_type = MatProps::rh_ep_rsf;
        else if (str == std::string("elasto-visco-plastic-rate-state-friction") ||
                 str == std::string("elasto-visco-plastic-rsf"))
            p.mat.rheol_type = MatProps::rh_evp_rsf;
        // Duvaut-Lions types: the plastic return of the matching type, relaxed over
        // mat.duvaut_lions_time (rheology.cxx, plastic_candidate()).
        else if (str == std::string("elasto-duvautlions")) {
            p.mat.rheol_type = MatProps::rh_ep;
            p.mat.duvaut_lions = true;
        }
        else if (str == std::string("elasto-visco-duvautlions")) {
            p.mat.rheol_type = MatProps::rh_evp;
            p.mat.duvaut_lions = true;
        }
        else if (str == std::string("elasto-duvautlions-rate-state-friction") ||
                 str == std::string("elasto-duvautlions-rsf")) {
            p.mat.rheol_type = MatProps::rh_ep_rsf;
            p.mat.duvaut_lions = true;
        }
        else if (str == std::string("elasto-visco-duvautlions-rate-state-friction") ||
                 str == std::string("elasto-visco-duvautlions-rsf")) {
            p.mat.rheol_type = MatProps::rh_evp_rsf;
            p.mat.duvaut_lions = true;
        }
        else {
            die_error(EXIT_CONFIG_VALUE, "unknown rheology: '", str, "'");
        }

        if ((p.mat.rheol_type & MatProps::rh_rsf) && !p.control.use_global_velocity_scaling) {
            p.control.use_global_velocity_scaling = true;
            std::cerr << "Warning: RSF rheology requires control.use_global_velocity_scaling=true. Forcing it on.\n";
        }
        // After the RSF rheologies force the global velocity scaling on.
        if (p.control.has_highpass_damping && p.control.use_global_velocity_scaling)
            die(EXIT_CONFIG_VALUE,
                "control.has_highpass_damping is not supported with "
                "control.use_global_velocity_scaling (on with every RSF rheology): the pseudo wave "
                "speed then changes over an earthquake cycle, and one damping rate and averaging "
                "time cannot follow it.");
        if (p.control.mass_scaling_reference_speed ==
                mass_scaling_speed_bulk &&
            !p.control.use_global_velocity_scaling) {
            die(EXIT_CONFIG_VALUE,
                "control.mass_scaling_reference_speed=bulk requires "
                "control.use_global_velocity_scaling=true.");
        }

        // Rheology-aware compaction-flow notices (rheol_type is only assigned just above).
        if (p.control.is_compaction_flow()
            && p.mat.damage_strain_scale > 0.0
            && !(p.mat.rheol_type & MatProps::rh_plastic)) {
            die_error(EXIT_CONFIG_VALUE, "mat.damage_strain_scale requires a plastic rheology (the damage grows "
                      "with the plastic strain increment).");
        }
        if (p.control.is_compaction_flow()) {
            if (p.mat.rheol_type & MatProps::rh_plastic) {
                // The hydrofracture pf cap margin is ten_max = min(max_tension,
                // cohesion/tan(friction)) (MatProps::plastic_props, used in evolve_pore_pressure).
                // Zero cohesion puts the one-sided cap on the McKenzie attractor pf = lithostat:
                // the noise-rectification regime.
                std::vector<double> coh0;
                get_numbers(vm, "mat.cohesion0", coh0, p.mat.nmat, "mat.num_materials", true);
                double coh_min = coh0.empty() ? 0.0 : *std::min_element(coh0.begin(), coh0.end());
                if (coh_min <= 0.0)
                    std::cerr << "Warning: porosity_evolution_option = 3 with a plastic rheology and "
                              << "min(mat.cohesion0) <= 0: the hydrofracture cap margin ten_max "
                              << "collapses to ~0, parking the pf cap on the lithostat attractor "
                              << "(known noise-rectification artifact). Set a finite cohesion0 / "
                              << "max_tension.\n";
            }
            else {
                // The paired 'if' above is the rh_plastic test, so this arm is every non-plastic
                // rheology (maxwell and elastic have no yield either; maxwell + compaction_yp_pair ships,
                // b2d-maxwell.cfg).
                std::cout << "  Compaction-flow note: non-plastic rheology -- the effective-stress "
                          << "shift and the hydrofracture pf cap are INACTIVE by design (no "
                          << "yield); overpressure is regulated by the compaction response.\n";
            }
        }

#ifdef THREED
        if ( p.mat.is_plane_strain ) {
            p.mat.is_plane_strain = false;
            std::cerr << "Warning: mat.is_plane_strain is not available in 3D.\n";
        }
#endif

        // phase_changes() implements only these; any other value would run to its first
        // phase-change step and die there. Old cfgs still name the removed 2 (upstream's
        // mid-ocean-ridge rule) and 4 (a marker flip of an earlier branch); 4 is retired: never reuse it.
        switch (p.mat.phase_change_option) {
        case 0: case 1: case 3: case 101:
            break;
        default:
            die(EXIT_CONFIG_VALUE, "mat.phase_change_option must be 0, 1, 3 or 101 (see --help).");
        }
        if (p.mat.phase_change_pressure_option != 0 && p.mat.phase_change_pressure_option != 1) {
            die(EXIT_CONFIG_VALUE, "mat.phase_change_pressure_option must be 0 or 1 (see --help).");
        }
        if (p.mat.phase_change_option != 0 && p.mat.nmat == 1) {
            die(EXIT_CONFIG_VALUE, "mat.phase_change_option is chosen, but mat.num_materials is 1.");
        }
        if (p.mat.phase_change_option == 1 && p.mat.nmat < 8) {
            die(EXIT_CONFIG_VALUE, "mat.phase_change_option is 1, but mat.num_materials is less than 8.");
        }
        // A base key left out of the cfg keeps its default 0, which names a real
        // material, so a rule that reads it would convert material 0. Every key
        // option 3 reads must be set. Checked before the alias checks below, which
        // would blame the symptom; a key whose default -1 is unset is left to the
        // range checks and check_phase_transition_rules(), which name it.
        if (p.mat.phase_change_option == 3)
            for (const char* key : phase_change_keys(p)) {
                const std::string full = std::string("mat.") + key;
                const int v = vm.as<int>(full);
                if (vm.defaulted(full) && v >= 0) {
                    const std::string msg = std::string("mat.phase_change_option 3 reads mat.") + key
                        + ", but the cfg does not set it, and its default " + std::to_string(v)
                        + " would name material " + std::to_string(v) + ".";
                    die(EXIT_CONFIG_VALUE, msg.c_str());
                }
            }
        // The serpentinization grid's inputs, checked only where it is built.
        if (uses_serpentinization_grid(p)) {
            const std::pair<const char*, int> serp_types[] = {
                {"mattype_mantle", p.mat.mattype_mantle},
                {"mattype_serpentinite", p.mat.mattype_serpentinite},
                {"mattype_oceanic_crust", p.mat.mattype_oceanic_crust},
                {"mattype_sediment", p.mat.mattype_sediment},
            };
            for (const auto& t : serp_types)
                if (t.second < 0 || t.second >= p.mat.nmat) {
                    const std::string msg = std::string("mat.phase_change_option 3 with "
                        "mat.has_serpentinization needs mat.") + t.first + " in [0, mat.num_materials).";
                    die(EXIT_CONFIG_VALUE, msg.c_str());
                }
            // The grid counts these as wet crust (counts_as_wet_crust() in phasechanges.cxx);
            // the mantle or serpentinite among them would trigger itself.
            const int wet_crust_types[] = { p.mat.mattype_oceanic_crust, p.mat.mattype_sediment,
                                            p.mat.mattype_sediment_rock };
            bool aliased = p.mat.mattype_mantle == p.mat.mattype_serpentinite;
            for (int t : wet_crust_types)
                aliased = aliased || t == p.mat.mattype_mantle || t == p.mat.mattype_serpentinite;
            if (aliased) {
                die(EXIT_CONFIG_VALUE, "mat.phase_change_option is 3, but mattype_mantle, mattype_serpentinite "
                    "and the wet-crust materials (mattype_oceanic_crust, mattype_sediment, and "
                    "mattype_sediment_rock when set) are not distinct.");
            }
            if (p.mat.serpentinization_thickness <= 0) {
                die(EXIT_CONFIG_VALUE, "mat.serpentinization_thickness must be positive.");
            }
            if (p.mat.serpentinization_max_depth <= 0) {
                die(EXIT_CONFIG_VALUE, "mat.serpentinization_max_depth must be positive.");
            }
            // The dominance test is a strict '>': at 1 no cell could be dominant.
            if (p.mat.wet_crust_fraction_threshold < 0 || p.mat.wet_crust_fraction_threshold >= 1) {
                die(EXIT_CONFIG_VALUE, "mat.wet_crust_fraction_threshold must be in [0, 1).");
            }
            if (p.mesh.vt_size <= 0) {
                die(EXIT_CONFIG_VALUE, "mesh.vt_size must be positive.");
            }
            // The wet-crust-below search steps down in whole grid cells; a thickness
            // under one cell examines no cell at all and serpentinization never fires.
            if (p.mat.serpentinization_thickness < p.mesh.resolution * p.mesh.vt_size) {
                die(EXIT_CONFIG_VALUE, "mat.serpentinization_thickness is smaller than one virtual-topology "
                    "cell (mesh.resolution * mesh.vt_size); the wet-crust-below search would examine no cell. "
                    "Raise the thickness or lower mesh.vt_size.");
            }
        }
        if (p.mat.phase_change_option == 3) {
            // Metamorphic products for the phase-change rule engine
            // (subduction_phase_changes): -1 (the default) or an in-range
            // material index. check_phase_transition_rules() then requires
            // the ones an active switch reads to be set.
            const int metamorphic_types[] = {
                p.mat.mattype_eclogite, p.mat.mattype_hydrous_mantle,
                p.mat.mattype_sediment_rock, p.mat.mattype_metasediment,
                p.mat.mattype_schist };
            for (int t : metamorphic_types)
                if (t != -1 && (t < 0 || t >= p.mat.nmat)) {
                    die(EXIT_CONFIG_VALUE, "mat.phase_change_option is 3, but a metamorphic "
                        "mat.mattype_* index is neither -1 (unset) nor in [0, mat.num_materials).");
                }
            check_phase_transition_rules(p);
        }

        // Each base mat.mattype_* below indexes the per-material arrays (rho0,
        // therm_cond, elemmarkers[e], ...) unchecked, so each must name an existing
        // material. The rule engine's indices (-1 = unset) are checked with
        // mat.phase_change_option 3 above, mattype_continental_crust with the
        // continental geotherm below.
        const std::pair<const char*, int> mattypes[] = {
            {"mattype_ref", p.mat.mattype_ref},
            {"mattype_mantle", p.mat.mattype_mantle},
            {"mattype_depleted_mantle", p.mat.mattype_depleted_mantle},
            {"mattype_meltable", p.mat.mattype_meltable},
            {"mattype_sediment", p.mat.mattype_sediment},
            {"mattype_mor_extrusion", p.mat.mattype_mor_extrusion},
            {"mattype_asthenosphere", p.mat.mattype_asthenosphere},
        };
        for (const auto& m : mattypes) {
            if (m.second < 0 || m.second >= p.mat.nmat) {
                die_error(EXIT_CONFIG_VALUE, "mat.", m.first, " (", m.second,
                          ") must be within [0, mat.num_materials-1] = [0, ", p.mat.nmat - 1, "].");
            }
        }
        // Each layer's mattype is counted into the per-material marker arrays, like the base ones above.
        if (p.ic.mattype_option == 1) {
            for (std::size_t i = 0; i < p.ic.layer_mattypes.size(); ++i) {
                const int mt = p.ic.layer_mattypes[i];
                if (mt < 0 || mt >= p.mat.nmat) {
                    die_error(EXIT_CONFIG_VALUE, "ic.layer_mattypes[", i, "] (", mt,
                              ") must be within [0, mat.num_materials-1] = [0, ", p.mat.nmat - 1,
                              "].");
                }
            }
        }
        // The continental geotherm indexes rho0 and therm_cond with it.
        if (p.ic.temperature_option == 1 &&
                (p.mat.mattype_continental_crust < 0 || p.mat.mattype_continental_crust >= p.mat.nmat)) {
            const std::string msg = "ic.temperature_option 1 needs mat.mattype_continental_crust ("
                + std::to_string(p.mat.mattype_continental_crust) + ") in [0, mat.num_materials).";
            die(EXIT_CONFIG_VALUE, msg.c_str());
        }

        // Geodynamic World Builder initial conditions
        if (p.sim.is_restarting && p.ic.is_restarting_weakzone && p.ic.weakzone_option == 936)
            die(EXIT_CONFIG_VALUE, "ic.weakzone_option 936 cannot re-seed the weak zone of a restart: "
                "set ic.is_restarting_weakzone = no, or choose another ic.weakzone_option.");
        if (p.ic.temperature_option == 936 || p.ic.mattype_option == 936 || p.ic.weakzone_option == 936) {
#ifndef USEGWB
            die(EXIT_UNSUPPORTED_LIB, "ic.temperature_option, ic.mattype_option or ic.weakzone_option "
                "936 needs the Geodynamic World Builder: build with usegwb=1.");
#endif
            if (p.ic.gwb_filename.empty())
                die(EXIT_CONFIG_VALUE, "ic.temperature_option, ic.mattype_option or ic.weakzone_option "
                    "936 needs ic.gwb_filename.");
            if (! std::ifstream(p.ic.gwb_filename)) {
                die_error(EXIT_IO_OPEN, "cannot open ic.gwb_filename '", p.ic.gwb_filename, "'.");
            }
        }
        if (p.ic.weakzone_option == 936 && p.ic.gwb_fault_is_gaussian && p.ic.weakzone_standard_deviation <= 0)
            die(EXIT_CONFIG_VALUE, "ic.gwb_fault_is_gaussian needs ic.weakzone_standard_deviation > 0.");
        // Option 3 (depth-integrated lithostat with thermal expansion) needs only the reference
        // material's rho0/alpha and the geotherm, so it is valid for one material, and it is
        // required for a thermally-expanded column: option 0 would make the IC lithostat
        // inconsistent with rho(e) and dilate the free surface. Only PREM (1, 2) and the
        // two-layer RTI profile (4) are excluded.
        if (p.mat.nmat == 1 && p.control.ref_pressure_option != 0
                            && p.control.ref_pressure_option != 3) {
            p.control.ref_pressure_option = 0;
            std::cerr << "Warning: mat.num_materials is 1, using simplest control.ref_pressure_option.\n";
        }
        // The values surface_processes() handles in this build; another one would stop the run at
        // its first surface update, and a fixed mesh never reaches one.
        {
            const int s = p.control.surface_process_option;
            if (s != 0 && s != 1 && s != 11 && s != 101 && s != 102) {
                std::ostringstream msg;
                msg << "control.surface_process_option = " << s << " is not one of 0, 1, 11, 101 and 102.";
                die(EXIT_CONFIG_VALUE, msg.str().c_str());
            }
#ifndef HAS_GOSPL_CPP_INTERFACE
            if (s == 11)
                die(EXIT_UNSUPPORTED_LIB, "control.surface_process_option = 11 (GoSPL) needs a build with usegospl=1.");
#endif
#ifdef THREED
            if (s == 102)
                die(EXIT_UNSUPPORTED_DIM, "control.surface_process_option = 102 is not available in 3D.");
#endif
            if (s == 1 || s == 102) {
                const Control& c = p.control;
                if (!std::isfinite(c.surface_diffusivity) || c.surface_diffusivity < 0)
                    die(EXIT_CONFIG_VALUE, "control.surface_diffusivity must be finite and nonnegative.");
#ifndef THREED
                if (!std::isfinite(c.surf_diff_ratio_terrig) || c.surf_diff_ratio_terrig < 0)
                    die(EXIT_CONFIG_VALUE, "control.surf_diff_ratio_terrig must be finite and nonnegative.");
                if (!std::isfinite(c.surf_diff_ratio_marine) || c.surf_diff_ratio_marine < 0)
                    die(EXIT_CONFIG_VALUE, "control.surf_diff_ratio_marine must be finite and nonnegative.");
                if (!std::isfinite(c.surface_diffusivity *
                                   std::max({1.0, c.surf_diff_ratio_terrig, c.surf_diff_ratio_marine})))
                    die(EXIT_CONFIG_VALUE, "control.surface_diffusivity times the largest diffusion ratio must be finite.");
#endif
            }
        }
        if (p.control.ref_pressure_option != 0 && p.mesh.zlength > prem_max_depth) {
            std::ostringstream msg;
            msg << std::setprecision(10) << "control.ref_pressure_option " << p.control.ref_pressure_option
                << " takes the PREM table, which ends at " << prem_max_depth << " m depth, but mesh.zlength = "
                << p.mesh.zlength << " m. Lower mesh.zlength or use control.ref_pressure_option 0.";
            die(EXIT_CONFIG_VALUE, msg.str().c_str());
        }
        if (p.mat.nmat == 1 && p.markers.replenishment_option != 1) {
            p.markers.replenishment_option = 1;
            std::cerr << "Warning: mat.num_materials is 1, using simplest markers.replenishment_option.\n";
        }
        if (p.markers.init_marker_option == 2 && !(p.markers.init_marker_spacing > 0))
            die(EXIT_CONFIG_VALUE, "markers.init_marker_spacing must be positive.");

        parse_period(vm, p.bc.num_vbc_period_x0, "bc.num_vbc_period_x0", "bc.vbc_period_x0",
                     p.bc.vbc_period_x0_time_in_yr, p.bc.vbc_period_x0_ratio);
        parse_period(vm, p.bc.num_vbc_period_x1, "bc.num_vbc_period_x1", "bc.vbc_period_x1",
                     p.bc.vbc_period_x1_time_in_yr, p.bc.vbc_period_x1_ratio);
        parse_period(vm, p.bc.num_vbc_period_y0, "bc.num_vbc_period_y0", "bc.vbc_period_y0",
                     p.bc.vbc_period_y0_time_in_yr, p.bc.vbc_period_y0_ratio);
        parse_period(vm, p.bc.num_vbc_period_y1, "bc.num_vbc_period_y1", "bc.vbc_period_y1",
                     p.bc.vbc_period_y1_time_in_yr, p.bc.vbc_period_y1_ratio);

        if (p.bc.num_wells < 0) {
            die(EXIT_CONFIG_VALUE, "fluid_source.num_wells must be >= 0.");
        }
        {
            if (p.ic.pore_pressure_option < 0 || p.ic.pore_pressure_option > 3 ||
                !std::isfinite(p.ic.pore_pressure_value) || !std::isfinite(p.ic.hydrostatic_head))
                die(EXIT_CONFIG_VALUE, "Invalid initial pressure option/value.");
            const bool cflow = p.control.is_compaction_flow();
            if (cflow != (p.ic.pore_pressure_option == 3) && p.ic.pore_pressure_option != 0)
                die_error(EXIT_CONFIG_VALUE, "ic.pore_pressure_option = 3 (lithostatic) is the compaction-flow "
                          "start, and compaction flow reads only 0 or 3; got ", p.ic.pore_pressure_option, ".");
            if (!cflow && p.ic.pore_pressure_offset != 0.0)
                die(EXIT_CONFIG_VALUE, "ic.pore_pressure_offset applies to compaction flow only "
                    "(control.porosity_evolution_option = 3).");
            if (p.ic.pore_pressure_option == 1 &&
                (p.bc.hbc_type[iboundx0] != hbc_prescribed_pressure ||
                 p.bc.hbc_type[iboundx1] != hbc_prescribed_pressure || !(p.mesh.xlength > 0)))
                die(EXIT_CONFIG_VALUE, "Linear initial pressure needs prescribed pressures on x0 and x1.");
        }
        for (int i = 0; i < nbdrytypes_hydro; ++i) {
            if (p.bc.hbc_type[i] < hbc_no_flow || p.bc.hbc_type[i] > hbc_outward_flux)
                die(EXIT_CONFIG_VALUE, "Hydraulic boundary types must be 0, 1, 2 or 3.");
            const std::string side = side_name[i];
            parse_period(vm, p.bc.num_hbc_period[i], "bc.num_hbc_period_" + side,
                         "bc.hbc_period_" + side, p.bc.hbc_period_time[i],
                         p.bc.hbc_period_ratio[i], YEAR2SEC);
            if (!std::isfinite(p.bc.hbc_val[i]))
                die(EXIT_CONFIG_VALUE, "Hydraulic face values must be finite.");
            if (!vm.defaulted("bc.hbc_reference_depth_" + side)) {
                if (p.bc.hbc_type[i] != hbc_prescribed_pressure || !std::isfinite(p.bc.hbc_reference_depth[i]))
                    die(EXIT_CONFIG_VALUE, "A hydraulic reference depth requires boundary type 2 and a finite depth.");
                p.bc.hbc_hydrostatic |= 1U << i;
            }
            require_finite({&p.bc.hbc_period_time[i], &p.bc.hbc_period_ratio[i]},
                           "Hydraulic period data must be finite.");
        }
        if (p.bc.num_wells > 0) {
            if (! p.control.has_hydraulic_diffusion) {
                die(EXIT_CONFIG_VALUE, "fluid_source.num_wells > 0 requires control.has_hydraulic_diffusion.");
            }
            const char *nw = "fluid_source.num_wells";
            get_numbers(vm, "fluid_source.well_x", p.bc.well_x, p.bc.num_wells, nw);
#ifdef THREED
            get_numbers(vm, "fluid_source.well_y", p.bc.well_y, p.bc.num_wells, nw);
#endif
            get_numbers(vm, "fluid_source.well_screen_top", p.bc.well_z_top, p.bc.num_wells, nw);
            get_numbers(vm, "fluid_source.well_screen_bottom", p.bc.well_z_bottom, p.bc.num_wells, nw);
            get_numbers(vm, "fluid_source.well_rate", p.bc.well_rate, p.bc.num_wells, nw);
            for (int w = 0; w < p.bc.num_wells; ++w) {
                if (! (p.bc.well_z_bottom[w] < p.bc.well_z_top[w]) ||
                    ! std::isfinite(p.bc.well_z_top[w] - p.bc.well_z_bottom[w]) ||
                    ! std::isfinite(p.bc.well_rate[w])) {
                    std::cerr << "Error: well " << w << " needs well_screen_bottom < well_screen_top and a finite well_rate.\n";
                    die(EXIT_CONFIG_VALUE);
                }
            }
            parse_period(vm, p.bc.num_well_period, "fluid_source.num_well_period",
                         "fluid_source.well_period", p.bc.well_period_time,
                         p.bc.well_period_ratio, YEAR2SEC);
            require_finite({&p.bc.well_x, &p.bc.well_y, &p.bc.well_z_top,
                            &p.bc.well_z_bottom, &p.bc.well_rate,
                            &p.bc.well_period_time, &p.bc.well_period_ratio},
                           "Well coordinates, rates and period table entries must be finite.");
        }

        if (p.ic.nhlayer < 0) {
            die(EXIT_CONFIG_VALUE, "ic.num_radiogenic_heat_layer must be >= 0.");
        }
        get_numbers(vm, "ic.radiogenic_heat_boundry", p.ic.radiogenic_heat_boundry, p.ic.nhlayer+1, "ic.num_radiogenic_heat_layer + 1");
        if (p.ic.radiogenic_heat_boundry[0] == -1)
            p.ic.radiogenic_heat_boundry[0] = 0;
        if (p.ic.radiogenic_heat_boundry[p.ic.nhlayer] == -1)
            p.ic.radiogenic_heat_boundry[p.ic.nhlayer] = p.mesh.zlength;

        get_numbers(vm, "ic.radiogenic_heat_mat_in_layer", p.ic.radiogenic_heat_mat_in_layer, p.ic.nhlayer, "ic.num_radiogenic_heat_layer", true);

        const char *nmat_key = "mat.num_materials";
        get_numbers(vm, "mat.rho0", p.mat.rho0, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.alpha", p.mat.alpha, p.mat.nmat, nmat_key, true);
        if (p.mesh.remesh_bottom_material < -1 || p.mesh.remesh_bottom_material >= p.mat.nmat)
            die(EXIT_CONFIG_VALUE, "mesh.remesh_bottom_material must be -1 or a valid material index.");

        if (p.mesh.force_balanced_stress_remap && (p.control.has_PT || p.control.has_hydraulic_diffusion))
            die(EXIT_CONFIG_VALUE, "mesh.force_balanced_stress_remap requires a dry run without PT.");
        // Compaction flow has its own post-remesh treatment (remesh()), and the force-balanced solve
        // clips to the total-stress yield surface, not to compaction flow's effective one. Untested.
        if (p.mesh.force_balanced_stress_remap && p.control.is_compaction_flow())
            die(EXIT_CONFIG_VALUE, "mesh.force_balanced_stress_remap is not tested with compaction flow "
                "(control.porosity_evolution_option = 3), which projects the remeshed stress itself.");

        get_numbers(vm, "mat.bulk_modulus", p.mat.bulk_modulus, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.shear_modulus", p.mat.shear_modulus, p.mat.nmat, nmat_key, true);
        read_anisotropy(vm, p);

        get_numbers(vm, "mat.visc_exponent", p.mat.visc_exponent, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.visc_coefficient", p.mat.visc_coefficient, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.visc_activation_energy", p.mat.visc_activation_energy, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.visc_activation_volume", p.mat.visc_activation_volume, p.mat.nmat, nmat_key, true);


        get_numbers(vm, "mat.heat_capacity", p.mat.heat_capacity, p.mat.nmat, nmat_key, true);
        const auto valid_adiabat = [&](int material) {
            return p.mat.heat_capacity[material] > 0 && std::isfinite(p.mat.heat_capacity[material]) &&
                   std::isfinite(p.mat.alpha[material]);
        };
        if (std::any_of(std::begin(p.bc.tbc_adiabatic), std::end(p.bc.tbc_adiabatic), [](bool active) { return active; }))
            for (int material = 0; material < p.mat.nmat; ++material)
                if (!valid_adiabat(material))
                    die(EXIT_CONFIG_VALUE, "An adiabatic temperature boundary requires finite alpha and positive finite heat capacity.");
        const bool bottom_temperature = !vm.defaulted("mesh.remesh_bottom_temperature");
        const bool bottom_reference = !vm.defaulted("mesh.remesh_bottom_reference_depth");
        if (bottom_temperature &&
            (!p.mesh.conservative_temperature_remap ||
             !(p.mesh.remesh_bottom_temperature > 0 && std::isfinite(p.mesh.remesh_bottom_temperature)) ||
             p.mesh.remesh_bottom_material < 0 || (p.mesh.remeshing_option != 1 && p.mesh.remeshing_option != 13)))
            die(EXIT_CONFIG_VALUE, "An inlet temperature requires conservative_temperature_remap, a positive value, a bottom material and remeshing option 1 or 13.");
        if (bottom_reference) {
            const int material = p.mesh.remesh_bottom_material;
            if (!bottom_temperature || !std::isfinite(p.mesh.remesh_bottom_reference_depth) || !valid_adiabat(material))
                die(EXIT_CONFIG_VALUE, "An adiabatic bottom inlet requires a temperature, finite reference depth and valid thermal properties.");
        }
        get_numbers(vm, "mat.therm_cond", p.mat.therm_cond, p.mat.nmat, nmat_key, true);
        if (!p.mat.conductivity_shapes.empty())
            for (double k : p.mat.therm_cond)
                if (!(k >= 0 && std::isfinite(k)))
                    die(EXIT_CONFIG_VALUE, "Tensor heat conduction requires finite nonnegative thermal conductivity.");
        get_numbers(vm, "mat.radiogenic_heat_prod", p.mat.radiogenic_heat_prod, p.mat.nmat, nmat_key, true);

        get_numbers(vm, "mat.pls0", p.mat.pls0, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.pls1", p.mat.pls1, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.cohesion0", p.mat.cohesion0, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.cohesion1", p.mat.cohesion1, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.friction_angle0", p.mat.friction_angle0, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.friction_angle1", p.mat.friction_angle1, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.dilation_angle0", p.mat.dilation_angle0, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.dilation_angle1", p.mat.dilation_angle1, p.mat.nmat, nmat_key, true);

        get_numbers(vm, "mat.duvaut_lions_time", p.mat.duvaut_lions_time, p.mat.nmat, nmat_key, true);
        for (double tau : p.mat.duvaut_lions_time)
            if (!(tau >= 0) || !std::isfinite(tau))
                die(EXIT_CONFIG_VALUE, "mat.duvaut_lions_time must be finite and >= 0.");
        if (!vm.defaulted("mat.duvaut_lions_time") && !p.mat.duvaut_lions)
            die(EXIT_CONFIG_VALUE, "mat.duvaut_lions_time needs a *-duvautlions rheology_type.");
        if (p.mat.duvaut_lions) {
            const bool relaxed = std::any_of(p.mat.duvaut_lions_time.begin(), p.mat.duvaut_lions_time.end(),
                                             [](double tau) { return tau > 0; });
            // The force-balanced remap projects the remeshed stress onto the yield limits,
            // which would remove the Duvaut-Lions overstress at every remesh.
            if (relaxed && p.mesh.force_balanced_stress_remap)
                die(EXIT_CONFIG_VALUE, "mesh.force_balanced_stress_remap would remove the Duvaut-Lions "
                    "overstress at each remesh; use it only with mat.duvaut_lions_time = 0.");
#ifdef ACC
            die(EXIT_CONFIG_VALUE, "The *-duvautlions rheologies have not been checked in GPU builds.");
#endif
        }

        // Per-material background porosity (empty list = scalar ic.porosity_blob_background).
        {
            std::string s = vm.str("ic.porosity_blob_background_mat");
            s.erase(std::remove_if(s.begin(), s.end(), ::isspace), s.end());
            if (s != "[]" && !s.empty())
                get_numbers(vm, "ic.porosity_blob_background_mat", p.ic.porosity_blob_background_mat,
                            p.mat.nmat, "mat.num_materials", true);
        }
        // mesh.mmg_metric_phi_sealed: damage only lowers phi_c, so a material whose background is not below the
        // intact percolation_threshold is never a sealed host.
        if (p.mesh.mmg_metric_phi_sealed) {
            const std::vector<double>& bg = p.ic.porosity_blob_background_mat;
            const double bg_min = bg.empty() ? p.ic.porosity_blob_background : *std::min_element(bg.begin(), bg.end());
            if (bg_min >= cf_phi_c(p))
                die(EXIT_CONFIG_VALUE, "mesh.mmg_metric_phi_sealed: no material is a sealed host -- the lowest "
                    "background melt (ic.porosity_blob_background_mat, else ic.porosity_blob_background) is not below "
                    "mat.percolation_threshold.");
        }

        // Hydraulic parameters
        const bool legacy_porosity = !vm.defaulted("mat.porosity");
        if (vm.as<int>("ic.porosity_option") != 0)
            die(EXIT_CONFIG_VALUE, "ic.porosity_option must be 0 (by material type).");
        if (legacy_porosity && !vm.defaulted("ic.porosity_by_mattype"))
            die(EXIT_CONFIG_VALUE, "Specify only ic.porosity_by_mattype or mat.porosity.");
        auto &reference = p.mat.permeability_reference_porosity;
        const bool common = read_numbers(vm.str("mat.reference_porosity"), reference, 0) != 0;
        const bool perm_only = read_numbers(vm.str("mat.permeability_reference_porosity"), reference, 0) != 0;
        if (common && perm_only)
            die(EXIT_CONFIG_VALUE, "Specify only mat.reference_porosity or mat.permeability_reference_porosity.");
        if (common || perm_only)
            get_numbers(vm, common ? "mat.reference_porosity" : "mat.permeability_reference_porosity",
                        reference, p.mat.nmat, nmat_key, true);
        if (common && !legacy_porosity && vm.defaulted("ic.porosity_by_mattype"))
            p.ic.porosity = reference;
        else
            get_numbers(vm, legacy_porosity ? "mat.porosity" : "ic.porosity_by_mattype",
                        p.ic.porosity, p.mat.nmat, nmat_key, true);
        if (reference.empty()) reference = p.ic.porosity;
        if (!std::all_of(p.ic.porosity.begin(), p.ic.porosity.end(),
                         [](double phi) { return phi >= 0 && phi <= 1; }))
            die(EXIT_CONFIG_VALUE, "Initial porosity must be between 0 and 1.");
        // One array, var.porosity, holds the melt fraction (ic.porosity_blob_*) or the hydraulic
        // pore fraction, never both.
        if (p.porosity_is_melt() && p.has_porosity())
            die(EXIT_CONFIG_VALUE, "Compaction flow (control.porosity_evolution_option = 3) and "
                "ic.has_porosity_blob keep the melt fraction in the porosity field: ic.porosity_by_mattype, "
                "mat.porosity and mat.reference_porosity must stay 0 and control.has_hydraulic_diffusion off.");
        if (p.control.has_hydraulic_diffusion)
            check_phase_transition_porosity(p);
        get_numbers(vm, "mat.pore_recovery_time", p.mat.pore_recovery_time, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.pore_recovery_temperature", p.mat.pore_recovery_temperature, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.pore_recovery_energy", p.mat.pore_recovery_energy, p.mat.nmat, nmat_key, true);
        for (int m = 0; m < p.mat.nmat; ++m) {
            const double tau = p.mat.pore_recovery_time[m], t0 = p.mat.pore_recovery_temperature[m];
            const double energy = p.mat.pore_recovery_energy[m];
            if (!(tau >= 0 && std::isfinite(tau) && t0 > 0 && std::isfinite(t0) &&
                  energy >= 0 && std::isfinite(energy)))
                die(EXIT_CONFIG_VALUE, "Pore recovery requires finite nonnegative time/activation energy and positive reference temperature.");
            if (tau > 0 && (p.control.porosity_evolution_option != 1 ||
                            !(p.mat.rheol_type & MatProps::rh_plastic) ||
                            !p.control.has_poroelastic_pressure_feedback))
                die(EXIT_CONFIG_VALUE, "Pore recovery requires porosity_evolution_option=1, plastic rheology and coupled pressure feedback.");
        }
        get_numbers(vm, "mat.dual_porosity_storage", p.mat.dual_porosity_storage, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.dual_porosity_exchange", p.mat.dual_porosity_exchange, p.mat.nmat, nmat_key, true);
        for (int m = 0; m < p.mat.nmat; ++m) {
            const double c = p.mat.dual_porosity_storage[m], h = p.mat.dual_porosity_exchange[m];
            if (!(std::isfinite(c) && c >= 0 && std::isfinite(h) && h >= 0) ||
                (h > 0 && !(c > 0 && p.control.has_hydraulic_diffusion)))
                die(EXIT_CONFIG_VALUE, "Matrix exchange requires positive storage and active hydraulic transport.");
        }
        get_numbers(vm, "mat.visc_fixed", p.mat.visc_fixed, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.biot_coeff", p.mat.biot_coeff, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.frame_yield", p.mat.frame_yield, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.failure_pressure_coeff", p.mat.failure_pressure_coeff, p.mat.nmat, nmat_key, true);
        if (vm.count("mat.critical_porosity") && !vm.defaulted("mat.critical_state_porosity"))
            die(EXIT_CONFIG_VALUE, "Specify only mat.critical_state_porosity or mat.critical_porosity.");
        get_numbers(vm, vm.count("mat.critical_porosity") ? "mat.critical_porosity" : "mat.critical_state_porosity",
                    p.mat.critical_state_porosity, p.mat.nmat, nmat_key, true);
        resolve_dilation_limits(p);
        const bool has_grain_bulk = vm.count("mat.bulk_modulus_s") != 0;
        const bool has_biot = !vm.defaulted("mat.biot_coeff");
        double_vec grain_bulk;
        if (has_grain_bulk)
            get_numbers(vm, "mat.bulk_modulus_s", grain_bulk, p.mat.nmat, nmat_key, true);
        for (int m = 0; m < p.mat.nmat; ++m) {
            const double phi = p.ic.porosity[m];
            const double a = has_grain_bulk ? 1-p.mat.bulk_modulus[m]/grain_bulk[m] : p.mat.biot_coeff[m];
            if (common && reference[m] != phi) {
                initialize_reference_material(p,m,reference[m],has_biot,grain_bulk);
            } else if (p.control.fluid_mass_option == 1 && phi > 0 && phi < a && a < 1 &&
                       p.mat.shear_modulus[m] > 0 && p.mat.ti_stiffness.empty()) {
                // A permeability-only measurement cannot set the frame calibration.
                initialize_reference_material(p,m,phi,has_biot,grain_bulk);
            }
        }
        for (int m = 0; m < p.mat.nmat; ++m)
            if (p.control.has_thermal_pressurization &&
                !(std::isfinite(p.mat.alpha[m]) && std::isfinite(p.mat.fluid_alpha[m])))
                die(EXIT_CONFIG_VALUE, "Thermal expansivities must be finite.");
        if (p.control.has_thermal_pressurization && !(p.mat.rheol_type & MatProps::rh_elastic))
            die(EXIT_CONFIG_VALUE, "Thermal pressurization requires a rheology with elastic bulk response.");
        if (p.control.has_darcy_heat_advection && !p.control.has_hydraulic_diffusion)
            die(EXIT_CONFIG_VALUE, "Darcy heat advection requires has_hydraulic_diffusion=true.");
        if (p.control.has_darcy_thermal_buoyancy) {
            if (!p.control.has_hydraulic_diffusion)
                die(EXIT_CONFIG_VALUE, "Darcy thermal buoyancy requires has_hydraulic_diffusion=true.");
            for (int m = 0; m < p.mat.nmat; ++m)
                if (!std::isfinite(p.mat.fluid_alpha[m]))
                    die(EXIT_CONFIG_VALUE, "Darcy thermal buoyancy requires finite mat.fluid_alpha.");
        }
        if (p.control.has_thermal_pressurization &&
            !(p.control.has_hydraulic_diffusion && p.control.has_thermal_diffusion))
            die(EXIT_CONFIG_VALUE, "Thermal pressurization requires hydraulic and thermal diffusion.");
        if (p.control.porosity_evolution_option < 0 || p.control.porosity_evolution_option > 3)
            die(EXIT_CONFIG_VALUE, "control.porosity_evolution_option must be 0, 1, 2 or 3.");
        // Option 3, the compaction-flow law, is checked with the fluid lists above.
        if (p.mat.hydraulic_permeability_evolves() && !p.control.hydraulic_porosity_evolves())
            die(EXIT_CONFIG_VALUE, "Evolving permeability requires control.porosity_evolution_option=1 or 2.");
        if (p.control.porosity_evolution_option == 2 && !(p.mat.rheol_type & MatProps::rh_plastic))
            std::cerr << "Plastic transport porosity stays fixed for a nonplastic rheology.\n";
        if (p.control.fluid_mass_option < 0 || p.control.fluid_mass_option > 1)
            die(EXIT_CONFIG_VALUE,"control.fluid_mass_option must be 0 or 1.");
        if (p.control.fluid_mass_option == 1) {
            if (p.mesh.conservative_temperature_remap)
                die(EXIT_CONFIG_VALUE, "Finite-density remapping already restores sensible heat. "
                    "Set mesh.conservative_temperature_remap=false to use the finite-density heat budget.");
            if (!(p.control.has_hydraulic_diffusion && p.control.has_poroelastic_pressure_feedback &&
                  p.control.is_quasi_static && p.control.porosity_evolution_option != 0 &&
                  (p.mat.rheol_type & MatProps::rh_elastic)))
                die(EXIT_CONFIG_VALUE,"Finite-density content requires coupled quasistatic hydraulics, evolving porosity and elastic bulk response.");
            if (has_temperature_transport(p) &&
                !(p.control.has_thermal_pressurization && p.control.has_darcy_heat_advection))
                die(EXIT_CONFIG_VALUE,"Finite-density heat transport requires thermal pressurization and fluid thermal advection.");
            if (p.control.surface_process_option != 0 ||
                (p.mat.nmat > 1 && p.mat.phase_change_option != 0) ||
                std::any_of(p.mat.dual_porosity_exchange.begin(),p.mat.dual_porosity_exchange.end(),[](double h) { return h > 0; }))
                die(EXIT_CONFIG_VALUE,"Finite-density content does not yet support surface processes, phase conversion or matrix exchange.");
            for (int m = 0; m < p.mat.nmat; ++m) {
                if (!(p.mat.rho0[m] > 0 && std::isfinite(p.mat.rho0[m]) &&
                      p.mat.alpha[m] >= 0 && std::isfinite(p.mat.alpha[m]) &&
                      p.mat.fluid_alpha[m] >= 0 && std::isfinite(p.mat.fluid_alpha[m]) &&
                      p.mat.heat_capacity[m] >= 0 && std::isfinite(p.mat.heat_capacity[m]) &&
                      p.mat.fluid_heat_capacity[m] > 0 && std::isfinite(p.mat.fluid_heat_capacity[m])))
                    die(EXIT_CONFIG_VALUE,"Finite-density content requires positive solid density/fluid heat capacity and nonnegative solid heat capacity.");
                if (p.mat.fluid_rho0[m] != p.mat.fluid_rho0[0] ||
                    p.mat.fluid_bulk_modulus[m] != p.mat.fluid_bulk_modulus[0] ||
                    p.mat.fluid_alpha[m] != p.mat.fluid_alpha[0] ||
                    p.mat.fluid_heat_capacity[m] != p.mat.fluid_heat_capacity[0] ||
                    p.mat.fluid_visc[m] != p.mat.fluid_visc[0])
                    die(EXIT_CONFIG_VALUE,"Finite-density content requires one common fluid across solid materials.");
            }
        }
        if (p.control.porosity_evolution_option == 1 && !p.control.has_hydraulic_diffusion)
            die(EXIT_CONFIG_VALUE, "Evolving hydraulic properties require has_hydraulic_diffusion=true.");
        if (p.control.has_hydraulic_diffusion ||
            p.control.is_compaction_flow()) {
            const auto positive = [](double x) { return x > 0 && std::isfinite(x); };
            if (p.control.has_hydraulic_diffusion)
                p.mat.grain_compressibility.resize(p.mat.nmat);
            for (int m = 0; m < p.mat.nmat; ++m) {
                const double phi = p.ic.porosity[m];
                const double kd = p.mat.bulk_modulus[m];
                const double failure_coeff = p.mat.failure_pressure_coeff[m];
                const double ref = p.mat.permeability_reference_porosity[m];
                if (p.control.hydraulic_porosity_evolves() && !(phi >= 0 && phi < 1))
                    die_error(EXIT_CONFIG_VALUE, "Evolving porosity requires 0 <= ic.porosity_by_mattype < 1. "
                              "Material ", m, " has porosity ", phi, ".");
                if (p.mat.hydraulic_permeability_evolves() &&
                    (!(ref >= 0 && ref < 1) || (ref == 0 && p.mat.hydraulic_perm[m] > 0)))
                    die(EXIT_CONFIG_VALUE, "Evolving positive permeability requires 0 < mat.reference_porosity < 1.");
                if (!positive(kd) ||
                    !(p.mat.shear_modulus[m] >= 0 && std::isfinite(p.mat.shear_modulus[m])) ||
                    !positive(p.mat.fluid_bulk_modulus[m]) ||
                    !positive(p.mat.fluid_visc[m]) ||
                    !positive(p.mat.fluid_rho0[m]) ||
                    !(p.mat.hydraulic_perm[m] >= 0 && std::isfinite(p.mat.hydraulic_perm[m])) ||
                    !(failure_coeff >= 0 && std::isfinite(failure_coeff))) {
                    std::cerr << "Invalid hydraulic properties for material " << m << ".\n";
                    die(EXIT_CONFIG_VALUE,
                        "Hydraulics and compaction flow require nonnegative finite failure_pressure_coeff, "
                        "positive finite bulk moduli, fluid_visc and fluid_rho0, "
                        "and nonnegative finite shear_modulus and hydraulic_perm.");
                }
                // Compaction flow carries its melt fraction in var.porosity (ic.porosity stays 0) and
                // keeps the single zero grain_compressibility (alpha = 1): no zeroing here.
                if (!p.control.has_hydraulic_diffusion) continue;
                double &alpha = p.mat.biot_coeff[m];
                if (phi == 0 && p.control.porosity_evolution_option) {
                    if (!p.control.fluid_mass_option || !p.mat.ti_stiffness.empty() || !(p.mat.shear_modulus[m] > 0))
                        die_error(EXIT_CONFIG_VALUE,"Material ", m, " has porosity 0. Pore creation requires finite-density flow "
                            "and isotropic stiffness with positive shear modulus.");
                    if (p.control.has_moving_mesh && p.mat.nmat > 1 && !p.mesh.conservative_material_remap) {
                        if (!vm.defaulted("mesh.conservative_material_remap"))
                            die(EXIT_CONFIG_VALUE,"Remapping created pores across materials requires mesh.conservative_material_remap=true.");
                        p.mesh.conservative_material_remap = true;
                        std::cout << "Enabling conservative material remapping for initially intact solids.\n";
                    }
                    if (p.mat.pore_recovery_time[m] > 0)
                        die(EXIT_CONFIG_VALUE,"Pore recovery requires pre-existing porosity in that material.");
                    if ((has_biot && alpha != 0) || (has_grain_bulk && grain_bulk[m] != kd))
                        die(EXIT_CONFIG_VALUE,"An intact zero-porosity material requires biot_coeff=0 and Kd=Ks.");
                    alpha = 0;
                    p.mat.grain_compressibility[m] = 1/kd;
                    // Without a porous measurement, ordinary spherical DEM
                    // is the unscaled member of the same family.
                    if (p.mat.frames.empty()) p.mat.frames.resize(p.mat.nmat);
                    auto &curve = p.mat.frames[m];
                    if (!curve.limit) curve = FrameCurve{kd,p.mat.shear_modulus[m],1.};
                    continue;
                }
                if (phi == 0) {
                    alpha = 0;
                    p.mat.failure_pressure_coeff[m] = 0;
                    p.mat.hydraulic_perm[m] = 0;
                    p.mat.dual_porosity_storage[m] = p.mat.dual_porosity_exchange[m] = 0;
                    continue;
                }
                // A TI skeleton has the Biot tensor alpha_ij = delta_ij - C_ijkk / (3 K_s)
                // (Cheng, 1997), which is the scalar delta_ij only for incompressible grains.
                if (!p.mat.ti_stiffness.empty() && (has_grain_bulk || alpha != 1))
                    die(EXIT_CONFIG_VALUE, "TI stiffness with hydraulics requires incompressible grains: "
                                           "biot_coeff = 1 and no bulk_modulus_s.");
                double &beta_s = p.mat.grain_compressibility[m];
                if (has_grain_bulk) {
                    const double ks = grain_bulk[m];
                    alpha = checked_biot(m, kd, ks, has_biot, alpha);
                    beta_s = 1 / ks;
                } else {
                    beta_s = (1 - alpha) / kd;
                }
                if (!(phi <= alpha && alpha <= 1 && std::isfinite(beta_s))) {
                    std::cerr << "Invalid hydraulic properties for material " << m << ".\n";
                    die(EXIT_CONFIG_VALUE, "Hydraulics requires 0 < porosity <= biot_coeff <= 1 and finite grain compressibility.");
                }
            }
        }
        get_numbers(vm, "mat.pore_saturation_option", p.mat.pore_saturation_option, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.pore_saturation_alpha", p.mat.pore_saturation_alpha, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.pore_saturation_n", p.mat.pore_saturation_n, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.pore_saturation_residual", p.mat.pore_saturation_residual, p.mat.nmat, nmat_key, true);
        {
            bool active = false;
            for (int m = 0; m < p.mat.nmat; ++m) {
                const int model = p.mat.pore_saturation_option[m];
                if (model < 0 || model > 3)
                    die(EXIT_CONFIG_VALUE, "mat.pore_saturation_option must be 0, 1, 2 or 3.");
                if (model == 0) continue;
                active = true;
                const double a = p.mat.pore_saturation_alpha[m], n = p.mat.pore_saturation_n[m];
                const double sr = p.mat.pore_saturation_residual[m];
                if (!(a > 0 && std::isfinite(a)) || !(sr >= 0 && sr < 1) ||
                    (model == 1 && !(n > 1 && std::isfinite(n))) ||
                    (model == 2 && !(n > 0 && std::isfinite(n))) ||
                    !(p.ic.porosity[m] > 0)) {
                    std::cerr << "Invalid pore saturation properties for material " << m << ".\n";
                    die(EXIT_CONFIG_VALUE,
                        "Pore saturation laws require finite alpha > 0, 0 <= pore_saturation_residual < 1, "
                        "porosity > 0, and pore_saturation_n > 1 (van Genuchten) or > 0 (Brooks-Corey).");
                }
            }
            if (active && !p.control.has_hydraulic_diffusion)
                die(EXIT_CONFIG_VALUE, "mat.pore_saturation_option > 0 requires has_hydraulic_diffusion=true.");
            if (active && (!p.mat.ti_stiffness.empty() || !p.mat.ti_viscosity_ratios.empty() ||
                           !p.mat.permeability_shapes.empty()))
                die(EXIT_CONFIG_VALUE,
                    "TI rheology and permeability tensors require fully saturated pores.");
            const int storage = p.mat.pore_saturation_storage_option;
            if (storage != 0 && storage != 1)
                die(EXIT_CONFIG_VALUE, "mat.pore_saturation_storage_option must be 0 or 1.");
            // With option 1 the content slope of a node at residual saturation
            // keeps this storage, which must stay positive.
            for (int m = 0; active && storage == 1 && p.control.fluid_mass_option == 0 && m < p.mat.nmat; ++m) {
                if (p.mat.pore_saturation_option[m] == 0) continue;
                const double phi = p.ic.porosity[m];
                const double floor = (p.mat.biot_coeff[m] - phi) * p.mat.grain_compressibility[m] +
                                     phi * p.mat.pore_saturation_residual[m] / p.mat.fluid_bulk_modulus[m];
                if (!(floor > 0)) {
                    std::cerr << "Invalid pore saturation storage for material " << m << ".\n";
                    die(EXIT_CONFIG_VALUE,
                        "mat.pore_saturation_storage_option = 1 requires (biot_coeff - porosity)/bulk_modulus_s "
                        "+ porosity*pore_saturation_residual/fluid_bulk_modulus > 0 for unsaturated materials.");
                }
            }
            const bool exchange = std::any_of(p.mat.dual_porosity_exchange.begin(), p.mat.dual_porosity_exchange.end(),
                                              [](double h) { return h > 0; });
            if (active && p.control.porosity_evolution_option == 1 && p.control.fluid_mass_option == 0)
                die(EXIT_CONFIG_VALUE, "Evolving porosity with retention requires control.fluid_mass_option=1.");
            if (active && (p.control.has_thermal_pressurization || p.control.has_darcy_heat_advection || exchange))
                die(EXIT_CONFIG_VALUE, "mat.pore_saturation_option > 0 does not yet support thermal coupling or matrix exchange.");
            if (!active && p.control.has_hydraulic_diffusion && has_temperature_transport(p)) {
                for (int m = 0; m < p.mat.nmat; ++m) {
                    const double phi = p.ic.porosity[m];
                    const double cs = p.mat.heat_capacity[m], cf = p.mat.fluid_heat_capacity[m];
                    const double solid = p.mat.rho0[m] * cs;
                    const double capacity = phi > 0 ? (1-phi)*solid + phi*p.mat.fluid_rho0[m]*cf : solid;
                    if (!(cs >= 0 && std::isfinite(cs) &&
                          (phi == 0 || (cf > 0 && std::isfinite(cf))) &&
                          capacity > 0 && std::isfinite(capacity) &&
                          p.mat.therm_cond[m] >= 0 && std::isfinite(p.mat.therm_cond[m])))
                        die(EXIT_CONFIG_VALUE, "Saturated heat transport requires nonnegative solid capacity and conductivity, positive fluid capacity in porous material, and positive bulk capacity.");
                }
            } else if (p.heat_point_sources.enabled) {
                for (int m = 0; m < p.mat.nmat; ++m)
                    if (!(p.mat.rho0[m] > 0 && std::isfinite(p.mat.rho0[m]) &&
                          p.mat.heat_capacity[m] > 0 && std::isfinite(p.mat.heat_capacity[m]) &&
                          p.mat.therm_cond[m] >= 0 && std::isfinite(p.mat.therm_cond[m])))
                        die(EXIT_CONFIG_VALUE, "Heat sources require positive finite solid density/capacity and nonnegative conductivity.");
            }
        }
        // Rate-and-state friction parameters
        get_numbers(vm, "mat.direct_a", p.mat.direct_a, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.evolution_b", p.mat.evolution_b, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.characteristic_velocity", p.mat.characteristic_velocity, p.mat.nmat, nmat_key, true);
        get_numbers(vm, "mat.characteristic_distance", p.mat.characteristic_distance, p.mat.nmat, nmat_key, true);
        if (p.mat.state_var_model < 0 || p.mat.state_var_model > 2) {
            die(EXIT_CONFIG_VALUE, "mat.state_var_model must be 0, 1, or 2.");
        }
        if (p.control.has_PT) {
            if (p.control.PT_use_running_scale &&
                (!vm.defaulted("control.PT_relative_tolerance") ||
                 !vm.defaulted("control.PT_absolute_tolerance")))
                std::cerr << "Warning: PT_use_running_scale ignores explicitly configured "
                          << "PT_relative_tolerance/PT_absolute_tolerance for physical steps; "
                          << "they still apply to initial equilibrium. Physical steps use "
                          << "epsilon=1e-6 and C=1000.\n";
            if (p.control.PT_max_iter < 1 || p.control.PT_stagnation_window < 0 ||
                p.control.PT_option < 0 || p.control.PT_option > 1 ||
                !(p.control.PT_CFL > 0 && p.control.PT_CFL <= 0.5) ||
                !(p.control.PT_Re > 0 && std::isfinite(p.control.PT_Re)) ||
                !(p.control.PT_relative_tolerance >= 0 && std::isfinite(p.control.PT_relative_tolerance)) ||
                !(p.control.PT_absolute_tolerance >= 0 && std::isfinite(p.control.PT_absolute_tolerance)) ||
                (p.control.PT_relative_tolerance == 0 && p.control.PT_absolute_tolerance == 0))
                die(EXIT_CONFIG_VALUE, "Invalid PT iteration, tolerance or relaxation parameters.");
        }
        if (p.control.rsf_dtheta_max > 0) {
            if (p.control.fixed_dt != 0.0) {
                die(EXIT_CONFIG_VALUE,
                    "control.rsf_dtheta_max requires control.fixed_dt=0.");
            }
            if (p.control.has_PT) {
                die(EXIT_CONFIG_VALUE,
                    "control.rsf_dtheta_max is not supported with "
                    "control.has_PT=true.");
            }
            if (p.ic.has_body_force_adjustment) {
                die(EXIT_CONFIG_VALUE,
                    "control.rsf_dtheta_max is not supported with "
                    "ic.has_body_force_adjustment=true.");
            }
            if (p.ic.isostasy_adjustment_time_in_yr > 0) {
                die(EXIT_CONFIG_VALUE,
                    "control.rsf_dtheta_max is not supported during "
                    "isostasy adjustment.");
            }
            if (!(p.mat.rheol_type & MatProps::rh_rsf)) {
                die(EXIT_CONFIG_VALUE,
                    "control.rsf_dtheta_max requires an RSF rheology.");
            }
            if (p.mat.state_var_model != 1) {
                die(EXIT_CONFIG_VALUE,
                    "control.rsf_dtheta_max requires the aging law "
                    "(mat.state_var_model=1).");
            }
            if (p.control.rsf_slip_rate_projection_option !=
                rsf_slip_rate_projection_total_strain_rate) {
                die(EXIT_CONFIG_VALUE,
                    "control.rsf_dtheta_max requires "
                    "control.rsf_slip_rate_projection_option=1.");
            }
        }
        if (p.mat.rheol_type & MatProps::rh_rsf) {
            for (int m = 0; m < p.mat.nmat; ++m) {
                if (!std::isfinite(p.mat.characteristic_velocity[m]) ||
                    p.mat.characteristic_velocity[m] <= 0.0) {
                    die_error(EXIT_CONFIG_VALUE,
                              "mat.characteristic_velocity must be > 0 for RSF materials ",
                              "(material index ", m, ").");
                }
                if (!std::isfinite(p.mat.characteristic_distance[m]) ||
                    p.mat.characteristic_distance[m] <= 0.0) {
                    die_error(EXIT_CONFIG_VALUE,
                              "mat.characteristic_distance must be > 0 for RSF materials ",
                              "(material index ", m, ").");
                }
            }
        }
    }

    //
    // source
    //
    {
        const auto finite_positive = [](double value) { return std::isfinite(value) && value > 0; };
        const auto finite = [](double value) { return std::isfinite(value); };
        if (p.source.slip_option < 0 || p.source.slip_option > 3) {
            die(EXIT_CONFIG_VALUE, "slip_source.slip_option must be 0, 1, 2 or 3.");
        }
        p.source.slip_start_time = p.source.slip_start_time_in_yr * YEAR2SEC;
        p.source.slip_duration = p.source.slip_duration_in_yr * YEAR2SEC;
        if (p.source.slip_option != 0) {
            if (p.mat.rheol_type == MatProps::rh_viscous) {
                die(EXIT_CONFIG_VALUE, "slip_source.slip_option needs a rheology with elasticity; "
                    "a viscous material has no elastic strain for the slip to load.");
            }
            const double end_time = p.source.slip_start_time + p.source.slip_duration;
            if (!std::isfinite(end_time) || p.source.slip_start_time_in_yr < 0 ||
                p.source.slip_duration_in_yr < 0) {
                die(EXIT_CONFIG_VALUE, "slip_source.slip_start_time_in_yr and slip_source.slip_duration_in_yr "
                    "must be finite, non-negative and have a finite end time in seconds.");
            }
            if (!finite_positive(p.source.band_halfwidth) ||
                !finite_positive(p.source.band_halfwidth * p.mesh.resolution)) {
                die(EXIT_CONFIG_VALUE, "slip_source.band_halfwidth must give a finite, positive width in metres.");
            }
        }
        if (p.source.slip_option == 1) {
            get_numbers(vm, "slip_source.patch_center", p.source.patch_center, NDIMS,
                        "the number of dimensions");
#ifdef THREED
            if (!finite_positive(p.source.patch_length)) {
                die(EXIT_CONFIG_VALUE, "slip_source.patch_length must be finite and > 0.");
            }
#endif
            if (!finite_positive(p.source.patch_width) || !finite_positive(p.source.patch_slip)) {
                die(EXIT_CONFIG_VALUE, "slip_source.patch_width and slip_source.patch_slip must be finite and > 0.");
            }
            if (!representable_slip_potency(p.source.patch_length, p.source.patch_width, p.source.patch_slip))
                die(EXIT_CONFIG_VALUE, "source patch dimensions and slip must give a finite, positive area and slip potency.");
            if (!std::all_of(p.source.patch_center.begin(), p.source.patch_center.end(), finite))
                die(EXIT_CONFIG_VALUE, "slip_source.patch_center coordinates must be finite.");
        }
        if (p.source.slip_option == 2) {
            get_numbers(vm, "slip_source.hypocenter", p.source.hypocenter, NDIMS,
                        "the number of dimensions");
            if (!finite_positive(p.source.magnitude)) {
                die(EXIT_CONFIG_VALUE, "slip_source.magnitude must be finite and > 0.");
            }
            if (!std::all_of(p.source.hypocenter.begin(), p.source.hypocenter.end(), finite))
                die(EXIT_CONFIG_VALUE, "slip_source.hypocenter coordinates must be finite.");
            if (p.source.scaling_relation_option != 1) {
                die(EXIT_CONFIG_VALUE, "slip_source.scaling_relation_option must be 1.");
            }
        }
        if (p.source.slip_option == 3) {
            if (p.source.subfault_filename.empty()) {
                die(EXIT_CONFIG_VALUE, "slip_source.subfault_filename must be given.");
            }
            p.source.subfaults = read_subfault_table(p.source.subfault_filename);
        }
        if (p.source.slip_option == 1 || p.source.slip_option == 2) {
            if (!std::isfinite(p.source.patch_strike) || !std::isfinite(p.source.patch_rake))
                die(EXIT_CONFIG_VALUE, "slip_source.patch_strike and slip_source.patch_rake must be finite.");
            if (!(p.source.patch_dip > 0 && p.source.patch_dip <= 90)) {
                die(EXIT_CONFIG_VALUE, "slip_source.patch_dip must be in (0, 90].");
            }
#ifndef THREED
            if (!slip_patch_is_in_plane(p.source.patch_strike, p.source.patch_dip,
                                        p.source.patch_rake)) {
                die(EXIT_CONFIG_VALUE, "In 2D, slip_source.patch_strike must be 0 or 180 and "
                    "slip_source.patch_rake 90 or -90 (in-plane dip slip).");
            }
#endif
        }
    }

#ifdef USEMPI
    check_mpi_support(p);
#endif
}


void get_input_parameters(const char* filename, Param& p)
{
    opt::Registry cfg;

    declare_parameters(cfg, p);
    // print help message
    if (std::strncmp(filename, "-h", 3) == 0 ||
        std::strncmp(filename, "--help", 7) == 0) {
        std::cout << "Config file options:\n" << cfg.help();
        const char* exe =
#ifdef THREED
            "dynearthsol3d"
#else
            "dynearthsol2d"
#endif
#ifdef ACC
            ".gpu"
#endif
            ;
        // The patterns are split across literals: a whole copy in .rodata would surface as a
        // stray match in the very extraction they describe.
        std::cout << "\nBuild snapshot:\n"
                     "  The build identity is embedded in the executable. A run\n"
                     "  prints it at start ([build][...] lines) unless\n"
                     "  sim.has_runtime_info_display = no; to read it from a binary\n"
                     "  without running it:\n"
                     "    strings " << exe << " | grep '^build"
                  << "\\.snapshot\\.'\n"
                     "  make snapshot_diff=1 also embeds the uncommitted code changes;\n"
                     "  extract them with:\n"
                     "    strings " << exe << " | sed -n '/^build\\.code-changes\\.beg"
                  << "in :$/,/^build\\.code-changes\\.e" << "nd   :$/p'\n";
        // Not die(): that prints an "[DES exit N] <category>" banner meant for
        // failures, and --help is a successful run with nothing to diagnose.
        std::exit(EXIT_OK);
    }
    read_parameters_from_file(filename, cfg);
    validate_parameters(cfg, p);
}
