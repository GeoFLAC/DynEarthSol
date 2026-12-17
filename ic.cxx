#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <sstream>

#include "constants.hpp"
#include "parameters.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "matprops.hpp"
#include "markerset.hpp"

#include "ic-read-temp.hpp"
#include "gwb.hpp"
#include "ic.hpp"
#include "utils.hpp"
#include "compaction_flow.hpp"

namespace {

    // First integral of the 1-D magma solitary-wave ODE in normalized variables
    // phi~ = phi/phi0, xi = distance/delta_c: with g = zeta~(phi~) * phi~' (zeta~ = the
    // normalized compaction-viscosity profile, see cf_magmon_speed in compaction_flow.hpp),
    //   g' = (phi~-1)/phi~^n - (1 - phi~^-n)/c.
    // For constant zeta~ = 1 this is the familiar phi~'' = accel form.
    static double magma_accel(double phi, double n_perm, double c)
    {
        const double pn = std::pow(phi, -n_perm);
        return (phi - 1.0) * pn - (1.0 - pn) / c;
    }

    class Zone
    {
    public:
        Zone() = default;
        Zone(const Zone&) = default;
        virtual ~Zone() = default;
        virtual bool contains(const double x[NDIMS]) const = 0;
    };

    class Empty_zone : public Zone
    {
    public:
        bool contains(const double x[NDIMS]) const {return false;}
    };


    class Planar_zone : public Zone
    {
    private:
        const double az, incl;
        const double halfwidth; // in meter
#ifdef THREED
        const double ymin, ymax; // in meter
#endif
        const double zmin, zmax; // in meter
        const double *x0;

    public:
        Planar_zone(const double center[NDIMS], double azimuth, double inclination, double halfwidth_,
#ifdef THREED
                    double ymin_, double ymax_,
#endif
                    double zmin_, double zmax_) :
            az(std::tan(azimuth * DEG2RAD)), incl(1/std::tan(inclination * DEG2RAD)), halfwidth(halfwidth_),
#ifdef THREED
            ymin(ymin_), ymax(ymax_),
#endif
            zmin(zmin_), zmax(zmax_),
            x0(center) // Copy the pointer only, not the data. The caller needs to keep center alive.
        {}

        bool contains(const double x[NDIMS]) const
        {
            // Is x within halfwidth distance to a plane cutting through x0?
            return (x[NDIMS-1] > zmin &&
                    x[NDIMS-1] < zmax &&
#ifdef THREED
                    x[1] > ymin &&
                    x[1] < ymax &&
#endif
                    std::fabs( (x[0] - x0[0])
#ifdef THREED
                               - az * (x[1] - x0[1])
#endif
                               + incl * (x[NDIMS-1] - x0[NDIMS-1]) ) < halfwidth );
        }
    };


    class General_planar_zone : public Zone
    {
        // Like Planar_zone but uses a proper unit normal (no degeneracy at azimuth=90° or
        // inclination=90°) and adds x_min/x_max bounding.
        //
        // Fault plane normal: n = (-cos(az)*sin(incl),  sin(az)*sin(incl),  -cos(incl))
        // Distance condition: |n · (x - x0)| < halfwidth  (true perpendicular distance)
    private:
        const double nx, nz; // unit normal components (always present)
#ifdef THREED
        const double ny;     // unit normal y-component (3D only)
        const double ymin, ymax; // in meter
#endif
        const double xmin, xmax; // in meter
        const double zmin, zmax; // in meter
        const double halfwidth;  // true perpendicular half-width, in meter
        const double *x0;

    public:
        General_planar_zone(const double center[NDIMS],
                            double azimuth, double inclination, double halfwidth_,
                            double xmin_, double xmax_,
#ifdef THREED
                            double ymin_, double ymax_,
#endif
                            double zmin_, double zmax_) :
            nx(-std::cos(azimuth * DEG2RAD) * std::sin(inclination * DEG2RAD)),
            nz(-std::cos(inclination * DEG2RAD)),
#ifdef THREED
            ny( std::sin(azimuth * DEG2RAD) * std::sin(inclination * DEG2RAD)),
            ymin(ymin_), ymax(ymax_),
#endif
            xmin(xmin_), xmax(xmax_),
            zmin(zmin_), zmax(zmax_),
            halfwidth(halfwidth_),
            x0(center) // pointer only — caller must keep center alive
        {}

        bool contains(const double x[NDIMS]) const
        {
            if (x[0]      <= xmin || x[0]      >= xmax) return false;
            if (x[NDIMS-1] <= zmin || x[NDIMS-1] >= zmax) return false;
#ifdef THREED
            if (x[1] <= ymin || x[1] >= ymax) return false;
#endif
            double dist = nx * (x[0] - x0[0])
                        + nz * (x[NDIMS-1] - x0[NDIMS-1]);
#ifdef THREED
            dist += ny * (x[1] - x0[1]);
#endif
            return std::fabs(dist) < halfwidth;
        }
    };


    class Multi_planar_zone : public Zone
    {
    private:
        // centers_storage must be populated before segments so that pointers remain valid
        std::vector<std::array<double, NDIMS>> centers_storage;
        std::vector<General_planar_zone> segments;

    public:
        Multi_planar_zone(int n,
                          const double_vec &xcenter,
#ifdef THREED
                          const double_vec &ycenter,
#endif
                          const double_vec &zcenter,
                          const double_vec &azimuth,
                          const double_vec &inclination,
                          const double_vec &halfwidth,
                          const double_vec &xmin,
                          const double_vec &xmax,
#ifdef THREED
                          const double_vec &ymin,
                          const double_vec &ymax,
#endif
                          const double_vec &zmin,
                          const double_vec &zmax)
        {
            centers_storage.resize(n);
            for (int i = 0; i < n; ++i) {
                centers_storage[i][0]       = xcenter[i];
#ifdef THREED
                centers_storage[i][1]       = ycenter[i];
#endif
                centers_storage[i][NDIMS-1] = zcenter[i];
            }
            segments.reserve(n);
            for (int i = 0; i < n; ++i) {
                segments.emplace_back(centers_storage[i].data(),
                                      azimuth[i], inclination[i], halfwidth[i],
                                      xmin[i], xmax[i],
#ifdef THREED
                                      ymin[i], ymax[i],
#endif
                                      zmin[i], zmax[i]);
            }
        }

        bool contains(const double x[NDIMS]) const
        {
            for (const auto &seg : segments)
                if (seg.contains(x)) return true;
            return false;
        }
    };


    class Ellipsoidal_zone : public Zone
    {
    private:
        const double *x0;
        double semi_axis2[NDIMS];

    public:
        Ellipsoidal_zone(const double center[NDIMS], const double semi_axis[NDIMS]) :
            x0(center) // Copy the pointer only, not the data. The caller needs to keep center alive.
        {
            for(int i=0; i<NDIMS; i++)
                semi_axis2[i] =  semi_axis[i] * semi_axis[i];
        }

        bool contains(const double x[NDIMS]) const
        {
            return ( (x[0] - x0[0])*(x[0] - x0[0])/semi_axis2[0]
#ifdef THREED
                     + (x[1] - x0[1])*(x[1] - x0[1])/semi_axis2[1]
#endif
                     + (x[NDIMS-1] - x0[NDIMS-1])*(x[NDIMS-1] - x0[NDIMS-1])/semi_axis2[NDIMS-1] < 1 );
        }
    };


    class Gaussian_planar_zone : public Zone
    {
        // Planar weak zone whose x-position is offset by a Gaussian function of y.
        // In any xz cross-section: identical to Planar_zone (azimuth + inclination).
        // In map view (xy): the fault trace follows x0 + A*exp(-(y-y0)^2 / 2*sigma^2).
    private:
        const double az, incl;
        const double halfwidth;
#ifdef THREED
        const double ymin, ymax;
#endif
        const double zmin, zmax;
        const double *x0;
        const double gaussian_amplitude; // x-shift at y=y0, in meters
        const double inv2sigma2;         // 1 / (2 * sigma^2)

    public:
        Gaussian_planar_zone(const double center[NDIMS], double azimuth, double inclination,
                             double halfwidth_,
#ifdef THREED
                             double ymin_, double ymax_,
#endif
                             double zmin_, double zmax_,
                             double amplitude, double sigma) :
            az(std::tan(azimuth * DEG2RAD)),
            incl(1 / std::tan(inclination * DEG2RAD)),
            halfwidth(halfwidth_),
#ifdef THREED
            ymin(ymin_), ymax(ymax_),
#endif
            zmin(zmin_), zmax(zmax_),
            x0(center),
            gaussian_amplitude(amplitude),
            inv2sigma2(1.0 / (2.0 * sigma * sigma))
        {}

        bool contains(const double x[NDIMS]) const
        {
            if (x[NDIMS-1] <= zmin || x[NDIMS-1] >= zmax) return false;
#ifdef THREED
            if (x[1] <= ymin || x[1] >= ymax) return false;
            const double dy = x[1] - x0[1];
            const double x_shift = gaussian_amplitude * std::exp(-dy * dy * inv2sigma2);
            return std::fabs( (x[0] - x0[0] - x_shift)
                              - az * dy
                              + incl * (x[NDIMS-1] - x0[NDIMS-1]) ) < halfwidth;
#else
            return std::fabs( (x[0] - x0[0])
                              + incl * (x[NDIMS-1] - x0[NDIMS-1]) ) < halfwidth;
#endif
        }
    };


    class Gaussian_distribution_point_zone : public Zone
    {
    private:
        const double *x0;
        const double standard_deviation; // in meter

    public:
        Gaussian_distribution_point_zone(const double center[NDIMS], double standard_deviation_) :
            x0(center), // Copy the pointer only, not the data. The caller needs to keep center alive.
            standard_deviation(standard_deviation_)
        {}

        bool contains(const double x[NDIMS]) const
        {
            return ( (x[0] - x0[0])*(x[0] - x0[0])
#ifdef THREED
                     + (x[1] - x0[1])*(x[1] - x0[1])
#endif
                     + (x[NDIMS-1] - x0[NDIMS-1])*(x[NDIMS-1] - x0[NDIMS-1]) < (standard_deviation * standard_deviation * 16.) );
        }
    };

    class Value
    {
    public:
        virtual ~Value() {};
        virtual double contains(const double x[NDIMS]) const = 0;
    };

    class Constant_value : public Value
    {
    public:
        double contains(const double x[NDIMS]) const {return 1.;}
    };

    class Gaussian_distribution_point_value : public Value
    {
    private:
        const double *x0;
        const double standard_deviation; // in meter

    public:
        Gaussian_distribution_point_value(const double center[NDIMS], double standard_deviation_) :
            x0(center), // Copy the pointer only, not the data. The caller needs to keep center alive.
            standard_deviation(standard_deviation_)
        {}

        double contains(const double x[NDIMS]) const
        {
            return exp(-( ((x[0] - x0[0])*(x[0] - x0[0])
#ifdef THREED
                     + (x[1] - x0[1])*(x[1] - x0[1])
#endif
                     + (x[NDIMS-1] - x0[NDIMS-1])*(x[NDIMS-1] - x0[NDIMS-1])) / (2.*standard_deviation*standard_deviation)));
        }
    };


void set_homogeneous_initial_stress(const Param &param, const Variables &var,
                                    tensor_t &stress, double_vec &stressyy,
                                    double_vec &old_mean_stress,
                                    tensor_t &strain)
{
    double imposed[NSTR];
    for (int i = 0; i < NSTR; ++i)
        imposed[i] = param.ic.initial_stress[i];
    const bool is_plane_strain = param.mat.is_plane_strain;

    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector copyin(imposed[0:NSTR]) async
    for (int e = 0; e < var.nelem; ++e) {
        TensorAccessor s = stress[e];
        TensorAccessor eps = strain[e];
        for (int i = 0; i < NSTR; ++i) {
            s[i] = imposed[i];
            eps[i] = 0.0;
        }
        old_mean_stress[e] = trace(s) / NDIMS;
        if (is_plane_strain)
            stressyy[e] = old_mean_stress[e];
    }
    #pragma acc wait
}


// The PREM table of ref_pressure_option 1 and 2 ends at prem_max_depth. input.cxx checks
// mesh.zlength against it, but an imported mesh can reach deeper than mesh.zlength, so
// check the depth of the mesh itself.
void check_prem_depth(const Param &param, const Variables &var)
{
    double zmin = 0;
    for (int i = 0; i < var.nnode; ++i)
        zmin = std::min(zmin, (*var.coord)[i][NDIMS-1]);
    if (-zmin > prem_max_depth) {
        std::ostringstream msg;
        msg << std::setprecision(10) << "control.ref_pressure_option " << param.control.ref_pressure_option
            << " takes the PREM table, which ends at " << prem_max_depth << " m depth, but the mesh reaches "
            << -zmin << " m. Use a shallower mesh or control.ref_pressure_option 0.";
        die(EXIT_CONFIG_VALUE, msg.str().c_str());
    }
}


} // anonymous namespace


void initial_stress_state(const Param &param, const Variables &var,
                          tensor_t &stress, double_vec &stressyy, double_vec &old_mean_stress, tensor_t &strain,
                          double &compensation_pressure)
{
    if (param.control.gravity == 0) {
        compensation_pressure = 0;
        if (param.ic.initial_stress_option == 1)
            set_homogeneous_initial_stress(
                param, var, stress, stressyy, old_mean_stress, strain);
        return;
    }

    if (param.control.ref_pressure_option == 1 ||
        param.control.ref_pressure_option == 2)
        check_prem_depth(param, var);

    // lithostatic condition for stress and strain
    double ks = var.mat->bulkm(0);

    // The reference pressure (rock and loading water) at each centroid, from update_ref_pressure_e.
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int e=0; e<var.nelem; ++e) {
        double p = (*var.ref_pressure_e)[e];
        if (param.control.ref_pressure_option == 1 ||
            param.control.ref_pressure_option == 2) {
            ks = var.mat->bulkm(e);
        }

        for (int i=0; i<NDIMS; ++i) {
            stress[e][i] = -p;
            strain[e][i] = -p / ks / NDIMS;
        }


        old_mean_stress[e] = trace(stress[e])/NDIMS;
        if (param.mat.is_plane_strain)
            stressyy[e] = -p;
    }

    // The Winkler base: the column below a rock surface at z = 0, with the water above z = 0.
    compensation_pressure = ref_pressure(param, -param.mesh.zlength) + loading_water_pressure(param, 0.0);

    // Winkler + melt: ref_pressure is melt-BLIND (option 3 reads rho0[mattype_ref] only), but the
    // base traction it anchors subtracts the LIVE melt-weighted rho_eff (bc.cxx) -- a DC net
    // UPWARD traction phi*(rho_s - rho_f)*g*L against the rho*g spring, driving an accelerating
    // rigid-body rise. Anchor on the ACTUAL initial overburden. Gated on the melt mode
    // (Param::porosity_is_melt()), not the compaction flow flag: rho_eff takes the mixture
    // branch there, so a frozen-in blob needs the same anchor.
    // VALIDITY: a t=0 snapshot. Melt sources and the phi pins move
    // sum(phi*vol) afterwards and the residual grows with that change; re-run, do not restart,
    // to pick it up (compensation_pressure is checkpointed).
    if (param.bc.has_winkler_foundation && param.porosity_is_melt()) {
        double melt_vol = 0.0, tot_vol = 0.0;
        for (int e = 0; e < var.nelem; ++e) {
            melt_vol += (*var.porosity)[e] * (*var.volume)[e];
            tot_vol  += (*var.volume)[e];
        }
        const double drho = param.mat.rho0[param.mat.mattype_ref] - cf_rho_f(param);
        const double dp = (melt_vol / tot_vol) * drho
                        * param.control.gravity * param.mesh.zlength;
        if (dp != 0.0) {   // melt-free runs subtract nothing and stay bit-exact
            compensation_pressure -= dp;
            std::cout << "  Winkler base: melt-corrected compensation_pressure by " << -dp
                      << " Pa (mean phi0 = " << melt_vol / tot_vol << ").\n";
        }
    }
}

void initial_stress_state_1d_load(const Param &param, const Variables &var,
                          tensor_t &stress, double_vec &stressyy, double_vec &old_mean_stress, tensor_t &strain,
                          double &compensation_pressure)
{
    if (param.control.gravity == 0) {
        compensation_pressure = 0;
        if (param.ic.initial_stress_option == 1)
            set_homogeneous_initial_stress(
                param, var, stress, stressyy, old_mean_stress, strain);
        return;
    }

    // Lithostatic stress and strain. loading_zz below -- the 1D surface load this variant
    // exists to add -- is still held at zero, so what this writes is the plain lithostatic
    // state, the same as initial_stress_state(). The load term's density would be
    // var.mat->rho(0), porosity-weighted with water under has_hydraulic_diffusion.
    double ks = var.mat->bulkm(0);
    double mu = var.mat->shearm(0);
    double lame = ks - (2.0 / 3.0) * mu;
    double loading_zz = 0.0;

    for (int e=0; e<var.nelem; ++e) {
        ConstArrayIndirectAccessor coord = var.coord->view_const((*var.connectivity)[e]);
        double zcenter = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            zcenter += coord[i][NDIMS-1];
        }
        zcenter /= NODES_PER_ELEM;

        double p = ref_pressure(param, zcenter);
        if (param.control.ref_pressure_option == 1 ||
            param.control.ref_pressure_option == 2) {
            ks = var.mat->bulkm(e);
            mu = var.mat->shearm(e);
            lame = ks - (2.0 / 3.0) * mu;
        }

#ifdef THREED
    for (int i=0; i<NDIMS; ++i) {
        if(i == 2)
        {
            stress[e][i] = -(p + loading_zz);
            strain[e][i] = -(p + loading_zz) / ks / NDIMS;
        }
        else
        {
            stress[e][i] = -(p + loading_zz)*lame/(lame + 2 * mu); 
            strain[e][i] = 0.0; // e_xx, e_yy = 0
        }
        }
#else
    for (int i=0; i<NDIMS; ++i) {
        if(i == 1)
        {
            stress[e][i] = -(p + loading_zz);
            strain[e][i] = -(p + loading_zz) / ks / NDIMS;
        }
        else
        {
            stress[e][i] = -(p + loading_zz)*lame/(lame + 2 * mu); // sigma_xx under uniaxial strain (e_xx = 0)
            strain[e][i] = 0.0;
        }
        }

        old_mean_stress[e] = trace(stress[e])/NDIMS; 
            
        if (param.mat.is_plane_strain)
            stressyy[e] = -(p + loading_zz)*lame/(lame + 2 * mu); 
#endif

    }

    compensation_pressure = ref_pressure(param, -param.mesh.zlength);
}

void initial_compaction_flow_state(const Param &param, const Variables &var,
                             double_vec &fluid_pressure)
{
    // Compaction flow (McKenzie compaction) flow IC: element-centered pore pressure set to
    // the fluid reference column (cf_pf_datum: hung from the surface) at each element centroid,
    // so the segregation flux starts ~0. Stored compression-positive: surface-hung Pf = -rho_f * g * z, with z up (z < 0 at
    // depth). Mirrors initial_hydrostatic_state but on elements instead of nodes.
    //
    // ic.pore_pressure_option = 3: start pf at the REFERENCE LITHOSTAT instead -- the McKenzie
    // background attractor (pf_target = P_s with P_c ~ 0), and the REQUIRED IC for
    // incremental rheologies with the bulk-Maxwell volumetric relaxation (rheology.cxx
    // rh_maxwell): there the solid mean stress relaxes toward -pf on tau_b = zeta/K (~years),
    // so a hydrostatic pf IC drags the whole column's mean stress from the seeded lithostat
    // toward the hydrostat before pf can rise -- gravity then dynamically compacts the column
    // and expels melt. With pf = lithostat both
    // relaxations start AT their fixed point and only the seeded blob perturbs it; the
    // background Darcy flux is the standard q0 (grad psi = -(rho_s_eff - rho_f) g) from t=0.
    // NOTE: no gravity==0 early-return (unlike initial_stress_state) -- at g = 0 both
    // reference profiles are 0 and only the offset applies; an early return would drop
    // ic.pore_pressure_offset in weightless benchmark boxes.
    const bool lith = param.ic.pore_pressure_option == 3;
    // Uniform pf offset (ic.pore_pressure_offset): with the top-row Dirichlet pin re-imposed from
    // step 1, this is a STEP boundary condition -- the pf-diffusion erfc benchmark.
    const double dp = param.ic.pore_pressure_offset;
    // Both reference profiles below the INITIAL surface (see initial_stress_state), so pf
    // starts ON the topography-corrected attractor. The hydrostatic pf IC uses the
    // surface-relative datum apply_pf_top_bc pins from step 1, or a non-flat initial mesh starts
    // with a rho_f*g*dz top-row discontinuity. elev() is all it reads.
    SurfaceTopo topo;
    topo.build(param, var, /*elev_only=*/true);
    const CfDatum datum = cf_datum_setup(param, var);

    for (int e = 0; e < var.nelem; ++e) {
        // lithostatic IC = the SOLID attractor -- read the prebuilt var.ref_pressure_e
        // (update_ref_pressure_e, the same single source as initial_stress_state);
        // hydrostatic IC = a FLUID column (elev: always columnar), still built from topo here.
        const bool fluid = !lith;
        fluid_pressure[e] = (fluid ? cf_pf_datum(datum, (*var.coord_e)[e][NDIMS-1], topo.elev((*var.coord_e)[e]),
                                           var.surf_ref->water.elev((*var.coord_e)[e]))
                            : (*var.ref_pressure_e)[e]) + dp;
    }
}

void initial_porosity_blob(const Param &param, const Variables &var,
                       double_vec &porosity)
{
    // Initial melt-fraction (porosity) blob seeded as a magma solitary wave (magmon).
    // For finite amplitude the primary path integrates the finite-amplitude 1D traveling-wave
    // ODE (for permeability exponent n) with RK4 into a normalized half-profile table and
    // samples it per element (radial distance, or vertical distance for a 1-D column).
    // The width-corrected sech^2 form  phi(e) = background + amplitude * sech^2(r / sigma),
    // r = |x_centroid - center|, is only the small-amplitude (A->1) limit and is used as a
    // fallback when the amplitude is negligible; a legacy Gaussian option also exists.
    // Note: sech^2 is NOT the exact solitary-wave solution, only its small-amplitude
    // asymptote (and ~sqrt(2) too narrow at finite amplitude).
    // Center and radius are given as fractions of the domain bounding box.
    if (!param.ic.has_porosity_blob)
        return;

    // Domain bounding box from the mesh, to map the fractional center/radius to absolute meters.
    double lo[NDIMS], hi[NDIMS];
    for (int d = 0; d < NDIMS; ++d) { lo[d] = 1e300; hi[d] = -1e300; }
    for (int n = 0; n < var.nnode; ++n) {
        ConstArrayAccessor x = (*var.coord)[n];
        for (int d = 0; d < NDIMS; ++d) {
            if (x[d] < lo[d]) lo[d] = x[d];
            if (x[d] > hi[d]) hi[d] = x[d];
        }
    }
    const double height = hi[NDIMS-1] - lo[NDIMS-1];

    double c[NDIMS];
    c[0] = lo[0] + param.ic.porosity_blob_x_center * (hi[0] - lo[0]);
#ifdef THREED
    c[1] = lo[1] + param.ic.porosity_blob_y_center * (hi[1] - lo[1]);
#endif
    c[NDIMS-1] = lo[NDIMS-1] + param.ic.porosity_blob_z_center * height;

    const double amp    = param.ic.porosity_blob_amplitude;
    const double phi0   = param.ic.porosity_blob_background;
    const double_vec& bg_mat = param.ic.porosity_blob_background_mat; // empty = scalar phi0
    if (phi0 <= 1.0e-10) {
        die_error(EXIT_CONFIG_VALUE, "porosity_blob_background must be > 1e-10 to build a solitary-wave seed.");
    }

    // Compaction length delta_c at the background state (McKenzie/Spiegelman):
    //   delta_c = sqrt(zeta * k / eta_f),  k = perm0*phi0^n,  zeta = r_zeta*eta(phi0)*phi0^-m.
    // eta_s is the UNWEAKENED background matrix viscosity. visc_min is correct for the
    // isoviscous solitary-wave benchmark (min == max); for a variable-viscosity run set
    // ic.porosity_blob_eta_s to the local matrix viscosity at the blob (the solver uses
    // (*var.viscosity)[e] in compaction_flow.cxx).
    // MELT WEAKENING: with compaction flow the solver's matrix viscosity carries the framework
    // weakening eta(phi) = eta_s*exp(-porosity_weakening*phi) (MatProps::visc, framework branch). zeta inherits
    // it, so the TRUE background compaction length uses eta(phi0) = eta_s*exp(-aphi0), and the
    // phi-dependence enters the traveling-wave problem through zeta~(f) (see cf_magmon_speed):
    // the wave is NARROWER than the constant-zeta magmon and the eigenvalue speed is LOWER than
    // 2A+1 (c = 6.05 vs 7 at the default alpha = 25 with phi0 = 0.03, A = 3).
    const double n_perm  = cf_n_perm(param);
    const double m_visc  = param.mat.compaction_viscosity_exponent;
    // the background matrix viscosity: the priority rule of cf_background_eta_s (compaction_flow.hpp)
    const int mref_es = (param.mat.mattype_ref >= 0 && param.mat.mattype_ref < param.mat.nmat)
                      ? param.mat.mattype_ref : 0;
    const double eta_s   = cf_background_eta_s(param.ic.porosity_blob_eta_s,
                                                param.mat.visc_fixed[mref_es],
                                                param.mat.visc_min);
    // DEVIATORIC compaction resistance: DES's momentum balance resists 1-D (uniaxial)
    // compaction with the deviatoric viscous stress IN ADDITION to the compaction pressure
    // P_c = -zeta*div(v_s): sigma'_zz = 2*eta*(dv/dz - div(v)/NDIMS) = C*eta*div(v) with
    // C = 2*(NDIMS-1)/NDIMS (1 in 2-D, 4/3 in 3-D; from the NDIMS-trace deviator this
    // code uses -- true plane strain would give 4/3) -- the classic
    // "zeta + 4/3 eta" effective compaction viscosity. The wave WIDTH scales with the total
    // resistance, so ignoring C seeds a wave sqrt((r_zeta+C)/r_zeta) too narrow, which then
    // slowly broadens and runs well below the eigenvalue speed for many compaction times; the
    // C-corrected width matches the emergent steady wave. The deviatoric term shares the
    // melt-weakening exp(-alpha*phi) but NOT the phi^-m of the r_zeta part, so it also enters
    // the zeta~(f) weighting below.
    // THE delta_c formula (cf_delta_c_bg) -- shared with the startup banner
    // and background_compaction_length; the shape weights below must read the same bundle.
    const CfDeltaCBg dcb = cf_delta_c_bg(param, eta_s);
    const double aphi0   = dcb.aphi0;
    const double C_dev   = dcb.c_dev;
    const double rz_m    = dcb.rz_m;
    const double delta_c = dcb.delta_c;

    // Finite-amplitude magma solitary wave. The traveling-wave shape phi~(xi) (phi~ = phi/phi0,
    // xi = distance/delta_c) of  phi_t + (phi^n)_z = [phi^n (phi^-m phi_t)_z]_z  with m = 0 obeys
    //   phi~'' = (phi~ - 1)/phi~^n - (1 - phi~^-n)/c ,  phi~(0)=A, phi~'(0)=0, phi~(inf)=1,
    // with amplitude A = phi_peak/phi0 = 1 + amp/phi0 and phase speed (eigenvalue)
    //   c = [ int_1^A (1 - s^-n) ds ] / [ int_1^A (s-1) s^-n ds ]   (= 2A+1 exactly for n=3).
    // This is the shape that translates STEADILY without dispersive shedding. The sech^2 is
    // only its small-amplitude (A->1) limit (and ~sqrt(2) too narrow at finite A). We integrate
    // the ODE once with RK4 (shooting from the peak) into a normalized half-profile table, then
    // sample it per element. The variable compaction viscosity (m_visc and/or melt weakening)
    // enters through zeta~(f) in both the eigenvalue and the shape ODE (see cf_magmon_speed).
    // Falls back to the (width-corrected) sech^2 only when the amplitude is negligible.
    const double A = 1.0 + amp / phi0;

    // Legacy Gaussian profile: phi = phi0 + amp*exp(-r^2/(2*sigma^2)), sigma = porosity_blob_radius*height.
    const bool   use_gaussian = param.ic.porosity_blob_gaussian;
    const double sigma_gauss  = param.ic.porosity_blob_radius * height;

    double_vec xi_tab, phi_tab;   // normalized half-profile (xi >= 0), uniform spacing dxi
    const double dxi = 0.01;      // table step in compaction lengths
    bool use_table = false;
    if (!use_gaussian && A > 1.0 + 1.0e-6) {
        // Phase speed c: the zeta~-weighted eigenvalue (compaction_flow.hpp). For m_visc = 0 and no
        // melt weakening this is the classic 2A+1 (n = 3). PAIR runs use the YPC15 finite-phi0
        // eigenvalue instead (barycentric -- the frame the shape ODE lives in): the pair's
        // momentum-anchored P_t feeds the fluid the (1-phi)*drho mixture buoyancy, which the
        // small-phi law ignores (the legacy path's lithostat anchor keeps the small-phi law
        // correct for it).
        const double rz_frac = rz_m / (rz_m + C_dev);
        const bool pair_law = param.control.compaction_yp_pair;
        const double c = pair_law
            ? cf_magmon_speed_pair_bary(A, n_perm, m_visc, aphi0, phi0, rz_frac)
            : cf_magmon_speed(A, n_perm, m_visc, aphi0, rz_frac);

        // Integrate the first-integral system  phi~' = g / zeta~(phi~),  g' = accel(phi~)
        // (g = zeta~*phi~', accel(p) = (p-1)/p^n - (1-p^-n)/c) outward from the peak
        // (xi=0, phi~=A, g=0) with RK4 until the saddle at phi~=1 is approached.
        // zeta~(f) = (rz_frac*f^-m_visc + 1-rz_frac) * exp(-aphi0*(f-1)) (see cf_magmon_speed);
        // constant zeta~ = 1 recovers the plain phi~'' = accel(phi~) scheme.
        // PAIR shape (YPC15 Eqs. 17-18, dimensionless, same shooting structure):
        //   phi~' = P / [zeta~ * (1-phi0)(c + phi0(1-phi0)) / (1-phi0*phi~)]
        //   P'    = [c(phi~-1) + (1-phi0)^2] / (phi~^n (1-phi0*phi~)) - (1-phi0*phi~)
        // which reduces to the legacy system at phi0 = 0 (P = c*g, identical trajectory).
        auto zeta_t = [m_visc, aphi0, rz_frac](double p) {
            return (rz_frac * std::pow(p, -m_visc) + 1.0 - rz_frac)
                 * std::exp(-aphi0 * (p - 1.0));
        };
        const double om_fr = (1.0 - phi0) * (c + phi0 * (1.0 - phi0));
        auto zeta_eff = [&](double p) {
            const double zt = zeta_t(p);
            return pair_law ? zt * om_fr / (1.0 - phi0 * p) : zt;
        };
        auto accel = [&](double p) {
            if (!pair_law) return magma_accel(p, n_perm, c);
            const double u = 1.0 - phi0 * p;
            return (c * (p - 1.0) + (1.0 - phi0) * (1.0 - phi0))
                   / (std::pow(p, n_perm) * u) - u;
        };
        const int    maxstep = 40000;     // xi up to 400*delta_c (tail decays exponentially)
        const double tail    = 1.0e-6;    // stop when phi~ - 1 < tail
        double xi = 0.0, phi = A, g = 0.0;   // g = zeta~(phi~) * phi~'  (pair: g = P)
        xi_tab.push_back(0.0);  phi_tab.push_back(A);
        for (int step = 0; step < maxstep; ++step) {
            const double k1p = g / zeta_eff(phi);
            const double k1v = accel(phi);
            const double k2p = (g + 0.5*dxi*k1v) / zeta_eff(phi + 0.5*dxi*k1p);
            const double k2v = accel(phi + 0.5*dxi*k1p);
            const double k3p = (g + 0.5*dxi*k2v) / zeta_eff(phi + 0.5*dxi*k2p);
            const double k3v = accel(phi + 0.5*dxi*k2p);
            const double k4p = (g +     dxi*k3v) / zeta_eff(phi +     dxi*k3p);
            const double k4v = accel(phi +     dxi*k3p);
            phi += dxi/6.0 * (k1p + 2*k2p + 2*k3p + k4p);
            g   += dxi/6.0 * (k1v + 2*k2v + 2*k3v + k4v);
            xi  += dxi;
            if (phi < 1.0) phi = 1.0;
            xi_tab.push_back(xi);  phi_tab.push_back(phi);
            if (phi - 1.0 < tail) break;
        }
        use_table = true;
    }

    // Width-corrected sech^2 fallback (small-amplitude A->1 limit; the shape factor is
    // m-independent). Reached only when the amplitude is negligible (A <= 1+1e-6) and the
    // Gaussian option is off; finite-amplitude cases with any m_visc go through the RK4
    // table above. sigma_fb still inherits m_visc through delta_c (via zeta), but the sqrt
    // shape-factor depends only on n and amp_ratio:
    //   sigma = delta_c * sqrt(12 / ((n-1) * amp_ratio)),  amp_ratio = amp/phi0.
    const double amp_ratio = amp / phi0;
    const double sigma_fb  = (n_perm > 1.0 && amp_ratio > 1.0e-12)
                           ? delta_c * std::sqrt(12.0 / ((n_perm - 1.0) * amp_ratio))
                           : delta_c;
    const double xi_max = use_table ? xi_tab.back() : 0.0;

    // LATERAL SEED for the 1-D column (porosity_blob_perturb). The column shape uses the vertical
    // distance alone, so it is EXACTLY uniform in x -- and a uniform state cannot select a
    // transverse wavelength, which is precisely what a channel-spacing test has to measure.
    // It is also the state that most strongly forces the coherent domain-wide piston mode. This
    // modulation has ZERO domain mean, so it does NOT remove the k=0 forcing -- it adds competing
    // k>0 content and relies on that content outgrowing the piston mode.
    // DEV(open, 2026-08-03): that the k>0 content outgrows the piston mode is an empirical
    //   expectation, not verified (doc/dev/compaction-flow.md, lateral-seed-piston).
    // So modulate the band's ANOMALY (phi - phi0, leaving the far field exactly at phi0):
    //   phi = phi0 + (phi_col - phi0) * (1 + eps * S(x)),
    //   S(x) = sum_d sum_{n=1..N} sin(2*pi*n*x_d/L_d + theta_n) / sqrt(N * n_horiz)
    // over the n_horiz = NDIMS-1 horizontal directions. The modes are fixed PHYSICAL wavelengths
    // L/1 .. L/N, NOT per-element noise: white noise has an h-dependent spectrum, so two
    // resolutions would start from physically different CONTINUUM seeds and a grid-convergence
    // comparison would mean nothing. (Two resolutions still sample that one continuum seed at
    // their own centroids, so they agree to O(h^2) -- and only while L/N stays resolved, which
    // input.cxx checks.) Phases are deterministic (golden-ratio sequence, no RNG), so the seed
    // is reproducible and every arm is identical. RMS modulation is eps/sqrt(2); worst-case peak
    // eps*sqrt(N*n_horiz) (input.cxx warns past 1, where the anomaly would change sign).
    // 3D LIMITATION: the sum is SEPARABLE, S(x) + S(y), so it contains only axis-aligned
    // wavevectors (kx,0) and (0,ky) -- never oblique ones. It cannot seed a hexagonal or oblique
    // channel pattern and biases 3D pattern selection onto the mesh axes. Fine for the 2D
    // spacing test it was written for; give 3D modes with both components before using it there.
    const double eps_pert = param.ic.porosity_blob_1d_column ? param.ic.porosity_blob_perturb : 0.0;
    const int    n_pert   = param.ic.porosity_blob_perturb_modes;
    const bool   do_pert  = (eps_pert != 0.0 && n_pert > 0);
    const int    n_horiz  = NDIMS - 1;
    double_vec   theta;                  // phase per (horizontal dim, mode); built once
    double       pert_norm = 0.0;
    if (do_pert) {
        const double golden = 0.6180339887498949;   // frac(golden ratio): low-discrepancy phases
        theta.resize((std::size_t)n_pert * n_horiz);
        for (std::size_t i = 0; i < theta.size(); ++i)
            theta[i] = 2.0 * M_PI * std::fmod((i + 1) * golden, 1.0);
        pert_norm = 1.0 / std::sqrt((double)(n_pert * n_horiz));
    }

    for (int e = 0; e < var.nelem; ++e) {
        ConstArrayIndirectAccessor coord = var.coord->view_const((*var.connectivity)[e]);
        double center[NDIMS] = {0};
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            for (int d = 0; d < NDIMS; ++d)
                center[d] += coord[i][d];
        for (int d = 0; d < NDIMS; ++d)
            center[d] /= NODES_PER_ELEM;

        // Distance from the wave center carrying the 1-D solitary-wave profile. Two shapes:
        //   porosity_blob_1d_column = false (default): full radial distance => localized blob
        //                         (circle in 2D / sphere in 3D), the standard radial-wave guess.
        //   porosity_blob_1d_column = true:  vertical distance only => horizontally-uniform 1-D column
        //                         (strict 1-D solitary-wave transport test).
        double r;
        if (param.ic.porosity_blob_1d_column) {
            r = std::fabs(center[NDIMS-1] - c[NDIMS-1]);
        } else {
            double r2 = 0.0;
            for (int d = 0; d < NDIMS; ++d)
                r2 += (center[d] - c[d]) * (center[d] - c[d]);
            r = std::sqrt(r2);
        }

        double phi;
        if (use_gaussian) {
            phi = phi0 + amp * std::exp(-(r * r) / (2.0 * sigma_gauss * sigma_gauss));
        } else if (use_table) {
            const double xi = r / delta_c;
            if (xi >= xi_max) {
                phi = phi0;                       // flat background beyond the table
            } else {
                int j = (int)(xi / dxi);
                if (j > (int)phi_tab.size() - 2) j = (int)phi_tab.size() - 2;
                const double t = (xi - j * dxi) / dxi;
                phi = phi0 * (phi_tab[j] * (1.0 - t) + phi_tab[j+1] * t);
            }
        } else {
            const double ch = std::cosh(r / sigma_fb);
            phi = phi0 + amp / (ch * ch);
        }

        if (do_pert) {
            double s = 0.0;
            for (int d = 0; d < n_horiz; ++d) {
                const double u = (center[d] - lo[d]) / (hi[d] - lo[d]);
                const std::size_t row = (std::size_t)d * n_pert;
                for (int n = 1; n <= n_pert; ++n)
                    s += std::sin(2.0 * M_PI * n * u + theta[row + (n - 1)]);
            }
            phi = phi0 + (phi - phi0) * (1.0 + eps_pert * s * pert_norm);
        }

        // Per-material background (ic.porosity_blob_background_mat): re-base the flat background on
        // the dominant marker material of the element; the anomaly (phi - phi0) rides on top.
        if (!bg_mat.empty()) {
            const int_vec& cnt = (*var.elemmarkers)[e];
            const int m_dom = int(std::max_element(cnt.begin(), cnt.end()) - cnt.begin());
            phi += bg_mat[m_dom] - phi0;
        }

        if (phi < 0.0) phi = 0.0;
        if (phi > 1.0) phi = 1.0;
        porosity[e] = phi;
    }
}

// The weak zone on any mesh: sets plstrain of the elements whose centroid lies in the zone and leaves
// the others untouched.
void initial_weak_zone(const Param &param, int nelem, const array_t &coord_all,
                       const conn_t &connectivity, double_vec &plstrain)
{
    if (param.ic.weakzone_option == 936) {
        // the GWB world's fault features, uniform or a Gaussian across each (gwb_fault_weight);
        // a host loop, since GWB runs only on the CPU
        for (int e=0; e<nelem; ++e) {
            ConstArrayIndirectAccessor coord = coord_all.view_const(connectivity[e]);
            double center[NDIMS] = {0};
            for (int i=0; i<NODES_PER_ELEM; ++i)
                for (int d=0; d<NDIMS; ++d)
                    center[d] += coord[i][d] / NODES_PER_ELEM;
            const double w = gwb_fault_weight(param, center);
            if (w > 0)
                plstrain[e] = param.ic.weakzone_plstrain * w;
        }
        return;
    }

    Zone *weakzone;
    Value *weakvalue;

    // TODO: adding different types of weak zone
    double weakzone_center[NDIMS]; // this variable must outlive weakzone
    switch (param.ic.weakzone_option) {
    case 0:
        weakzone = new Empty_zone();
        weakvalue = new Constant_value();
        break;
    case 1:
        // a planar weak zone, cut through top center
        weakzone_center[0] = param.ic.weakzone_xcenter * param.mesh.xlength;
#ifdef THREED
        weakzone_center[1] = param.ic.weakzone_ycenter * param.mesh.ylength;
#endif
        weakzone_center[NDIMS-1] = -param.ic.weakzone_zcenter * param.mesh.zlength;
        weakzone = new Planar_zone(weakzone_center,
                                   param.ic.weakzone_azimuth,
                                   param.ic.weakzone_inclination,
                                   param.ic.weakzone_halfwidth * param.mesh.resolution,
#ifdef THREED
                                   param.ic.weakzone_y_min * param.mesh.ylength,
                                   param.ic.weakzone_y_max * param.mesh.ylength,
#endif
                                   -param.ic.weakzone_depth_max * param.mesh.zlength,
                                   -param.ic.weakzone_depth_min * param.mesh.zlength);
        weakvalue = new Constant_value();
        break;
    case 2:
        // a ellipsoidal weak zone
        double semi_axis[NDIMS];
        weakzone_center[0] = param.ic.weakzone_xcenter * param.mesh.xlength;
        semi_axis[0] = param.ic.weakzone_xsemi_axis;
#ifdef THREED
        weakzone_center[1] = param.ic.weakzone_ycenter * param.mesh.ylength;
        semi_axis[1] = param.ic.weakzone_ysemi_axis;
#endif
        weakzone_center[NDIMS-1] = -param.ic.weakzone_zcenter * param.mesh.zlength;
        semi_axis[NDIMS-1] = param.ic.weakzone_zsemi_axis;
        weakzone = new Ellipsoidal_zone(weakzone_center, semi_axis);
        weakvalue = new Constant_value();
        break;
    case 3:
        // a Gaussian distribution point weak zone
        weakzone_center[0] = param.ic.weakzone_xcenter * param.mesh.xlength;
#ifdef THREED
        weakzone_center[1] = param.ic.weakzone_ycenter * param.mesh.ylength;
#endif
        weakzone_center[NDIMS-1] = -param.ic.weakzone_zcenter * param.mesh.zlength;
        weakzone = new Gaussian_distribution_point_zone(weakzone_center, param.ic.weakzone_standard_deviation);
        weakvalue = new Gaussian_distribution_point_value(weakzone_center, param.ic.weakzone_standard_deviation);
        break;
    case 4:
        // Planar weak zone with Gaussian map-view shape.
        // In any xz cross-section: same geometry as case 1 (azimuth + inclination + halfwidth).
        // In map view: fault x-position is shifted by A*exp(-(y-y0)^2/(2*sigma^2)),
        // producing a Gaussian bulge along strike.
        weakzone_center[0] = param.ic.weakzone_xcenter * param.mesh.xlength;
#ifdef THREED
        weakzone_center[1] = param.ic.weakzone_ycenter * param.mesh.ylength;
#endif
        weakzone_center[NDIMS-1] = -param.ic.weakzone_zcenter * param.mesh.zlength;
        weakzone = new Gaussian_planar_zone(weakzone_center,
                                            param.ic.weakzone_azimuth,
                                            param.ic.weakzone_inclination,
                                            param.ic.weakzone_halfwidth * param.mesh.resolution,
#ifdef THREED
                                            param.ic.weakzone_y_min * param.mesh.ylength,
                                            param.ic.weakzone_y_max * param.mesh.ylength,
#endif
                                            -param.ic.weakzone_depth_max * param.mesh.zlength,
                                            -param.ic.weakzone_depth_min * param.mesh.zlength,
                                            param.ic.weakzone_gaussian_amplitude,
                                            param.ic.weakzone_standard_deviation);
        weakvalue = new Constant_value();
        break;
    case 5:
    {
        // multiple general planar segments (or one with num_segments=1);
        // uses unit-normal formulation with x_min/x_max bounding.
        // A point is in the weakzone if any segment contains it.
        const int n = param.ic.weakzone_num_segments;
        double_vec xc(n), zc(n);
        for (int i = 0; i < n; ++i) {
            xc[i] = param.ic.weakzone_segments_xcenter[i] * param.mesh.xlength;
            zc[i] = -param.ic.weakzone_segments_zcenter[i] * param.mesh.zlength;
        }
        double_vec xmin_seg(n), xmax_seg(n);
        for (int i = 0; i < n; ++i) {
            xmin_seg[i] = param.ic.weakzone_segments_x_min[i] * param.mesh.xlength;
            xmax_seg[i] = param.ic.weakzone_segments_x_max[i] * param.mesh.xlength;
        }
        double_vec zmin_seg(n), zmax_seg(n);
        for (int i = 0; i < n; ++i) {
            zmin_seg[i] = -param.ic.weakzone_segments_depth_max[i] * param.mesh.zlength;
            zmax_seg[i] = -param.ic.weakzone_segments_depth_min[i] * param.mesh.zlength;
        }
        double_vec hw(n);
        for (int i = 0; i < n; ++i)
            hw[i] = param.ic.weakzone_segments_halfwidth[i] * param.mesh.resolution;
#ifdef THREED
        double_vec yc(n), ymin_seg(n), ymax_seg(n);
        for (int i = 0; i < n; ++i) {
            yc[i]       = param.ic.weakzone_segments_ycenter[i] * param.mesh.ylength;
            ymin_seg[i] = param.ic.weakzone_segments_y_min[i]   * param.mesh.ylength;
            ymax_seg[i] = param.ic.weakzone_segments_y_max[i]   * param.mesh.ylength;
        }
        weakzone = new Multi_planar_zone(n, xc, yc, zc,
                                         param.ic.weakzone_segments_azimuth,
                                         param.ic.weakzone_segments_inclination,
                                         hw,
                                         xmin_seg, xmax_seg,
                                         ymin_seg, ymax_seg,
                                         zmin_seg, zmax_seg);
#else
        weakzone = new Multi_planar_zone(n, xc, zc,
                                         param.ic.weakzone_segments_azimuth,
                                         param.ic.weakzone_segments_inclination,
                                         hw,
                                         xmin_seg, xmax_seg,
                                         zmin_seg, zmax_seg);
#endif
        weakvalue = new Constant_value();
        break;
    }
    default:
        die_error(EXIT_CONFIG_VALUE, "unknown weakzone_option: ", param.ic.weakzone_option);
    }

    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int e=0; e<nelem; ++e) {
        ConstArrayIndirectAccessor coord = coord_all.view_const(connectivity[e]);
        // the coordinate of the center of this element
        double center[NDIMS] = {0};
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            for (int d=0; d<NDIMS; ++d) {
                center[d] += coord[i][d];
            }
        }
        for (int d=0; d<NDIMS; ++d) {
            center[d] /= NODES_PER_ELEM;
        }

        if (weakzone->contains(center))
            plstrain[e] = param.ic.weakzone_plstrain * weakvalue->contains(center);
    }

    delete weakzone;
    delete weakvalue;
}

void initial_weak_zone(const Param &param, const Variables &var,
                       double_vec &plstrain)
{
    initial_weak_zone(param, var.nelem, *var.coord, *var.connectivity, plstrain);
}

void initial_friction_coeff(const Param &param, const Variables &var,
                            double_vec &friction_coeff)
{
    const auto get_param_value = [](const double_vec& values, int m) -> double {
        if (values.empty()) return 0.0;
        if (values.size() == 1) return values[0];
        const int idx = std::min<int>(m, static_cast<int>(values.size()) - 1);
        return values[idx];
    };

    for (int e = 0; e < var.nelem; ++e) {
        double friction_angle_sum = 0.0;
        int nsum = 0;
        const int_vec& mk = (*var.elemmarkers)[e];
        for (int m = 0; m < param.mat.nmat; ++m) {
            const int k = mk[m];
            if (k == 0) continue;
            friction_angle_sum += get_param_value(param.mat.friction_angle0, m) * k;
            nsum += k;
        }

        double avg_angle = 0.0;
        if (nsum > 0) {
            avg_angle = friction_angle_sum / nsum;
        }
        friction_coeff[e] = std::tan(DEG2RAD * avg_angle);
    }
}

void initial_state_variable(const Param &param, const Variables &var,
                            double_vec &state_variable)
{
    const auto get_param_value = [](const double_vec& values, int m) -> double {
        if (values.empty()) return 0.0;
        if (values.size() == 1) return values[0];
        const int idx = std::min<int>(m, static_cast<int>(values.size()) - 1);
        return values[idx];
    };

    for (int e = 0; e < var.nelem; ++e) {
        double c_sum = 0.0;
        double d_sum = 0.0;
        int nsum = 0;
        const int_vec& mk = (*var.elemmarkers)[e];
        for (int m = 0; m < param.mat.nmat; ++m) {
            const int k = mk[m];
            if (k == 0) continue;
            c_sum += get_param_value(param.mat.characteristic_velocity, m) * k;
            d_sum += get_param_value(param.mat.characteristic_distance, m) * k;
            nsum += k;
        }

        if (nsum == 0) {
            state_variable[e] = 1e9;
            continue;
        }

        const double c_avg = c_sum / nsum;
        const double d_avg = d_sum / nsum;
        if (c_avg <= 0.0) {
            state_variable[e] = 1e9;
        } else {
            state_variable[e] = d_avg / c_avg;
        }
    }
}


void radiogenic_heat_and_adiabat(const Param &param, const Variables &var, double_vec &temperature,
                                 double_vec &radiogenic_source, MarkerSet &ms, int_vec2D &elemmarkers, int_vec2D& markers_in_elem)
{
    // Continental geotherm
    // After HasterokChapman 2011
    const double F = 0.74; // Partition coefficient

    const bool fixed_adiabat = param.bc.tbc_adiabatic[iboundz0];
    const int mantle = param.mat.mattype_asthenosphere;
    const double mantle_gradient = fixed_adiabat
        ? adiabatic_gradient(param.mat.alpha[mantle], param.control.gravity, param.mat.heat_capacity[mantle])
        : 0.;
    const double mantle_temperature = fixed_adiabat ? thermal_boundary_value(param, iboundz0) : param.bc.mantle_temperature;
    const double mantle_reference_depth = fixed_adiabat ? param.bc.tbc_reference_depth[iboundz0] : 0.;
    const int nlayer = param.ic.nhlayer;
    const double_vec& layer_bdy = param.ic.radiogenic_heat_boundry;

    int_vec in_asth(var.nnode, 0);
    double_vec dT_layer_init(nlayer), thickness(nlayer);
    double_vec rho(nlayer), cond(nlayer), hp(nlayer);

    for (int i=0;i<nlayer;i++) {
        int mat = param.ic.radiogenic_heat_mat_in_layer[i];

        cond[i] = param.mat.therm_cond[mat];
        rho[i] = param.mat.rho0[mat];
        hp[i] = param.mat.radiogenic_heat_prod[mat];

        thickness[i] = layer_bdy[i+1] - layer_bdy[i];
    }

    double wx_r = 1./param.ic.radiogenic_heat_dome_width;

#ifdef THREED
    double az = param.ic.radiogenic_heat_dome_azimuth * DEG2RAD;
    double wy_r;
    if (param.ic.radiogenic_heat_dome_width_y == 0) {
        wy_r = 1./param.ic.radiogenic_heat_dome_width;
    } else if (param.ic.radiogenic_heat_dome_width_y < 0.0) {
        wy_r = 0.;
    } else {
        wy_r = 1./param.ic.radiogenic_heat_dome_width_y;
    }
#endif


    for (int n=0;n<var.nnode;n++) {
        ConstArrayAccessor p = (*var.coord)[n];
        const double z = -p[NDIMS-1];
        // The continental reference profile uses alpha/c_p = 4e-8 kg/J.
        const double zPotT = fixed_adiabat
            ? adiabatic_temperature(mantle_temperature, mantle_reference_depth, mantle_gradient, -z)
            : mantle_temperature * std::exp(param.control.gravity * z * 4e-8);

        double radius_sq;
        double dx = p[0] - param.ic.radiogenic_heat_dome_center_x * param.mesh.xlength;
#ifdef THREED
        double dy = p[1] - param.ic.radiogenic_heat_dome_center_y * param.mesh.ylength;
        double dx_rot = dx * std::cos(az) - dy * std::sin(az);
        double dy_rot = dx * std::sin(az) + dy * std::cos(az);
        radius_sq = std::pow(dx_rot * wx_r, 2) + std::pow(dy_rot * wy_r, 2);
#else
        radius_sq = std::pow(dx * wx_r, 2);
#endif

        const double xsfh = param.ic.surface_heat_flux + param.ic.radiogenic_heat_dome_amplitude / 1e6 * exp(-radius_sq);
        hp[0] = (1. - F)*xsfh/rho[0]/layer_bdy[1];

        double t = param.bc.surface_temperature;
        double q = xsfh;

        for (int i=0;i<nlayer;i++) {
            if ( z >= layer_bdy[i]) {
                double dd = std::min(z - layer_bdy[i], thickness[i]);
                t += q * dd / cond[i] - (rho[i] * hp[i]) / (2. * cond[i]) * dd * dd;
                q -= rho[i] * hp[i] * dd;
            }

            if (t > zPotT) {
                in_asth[n] = 1;
                break;
            }
        }

        if (in_asth[n])
            t = zPotT;
        else {
            double rs = 0.;
            for (int i=0;i<nlayer;i++)
                if ( z >= layer_bdy[i])
                    rs = hp[i];

            const int npatch = var.support.size(n);
            const int* patch = var.support.patch(n);
            for (int i=0;i<npatch;i++)
                radiogenic_source[patch[i]] += rs/NODES_PER_ELEM;
        }

        temperature[n] = t;
    }

    for (int m=0; m<ms.get_nmarkers(); ++m) {
        int e = ms.get_elem(m);
        ConstShapefnAccessor eta = ms.get_eta(m);
        int current_mt = ms.get_mattype(m);
        ConstConnAccessor conn = (*var.connectivity)[e];
        double t = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            t += in_asth[conn[i]] * eta[i];

        if (t >= 0.5 && current_mt != param.mat.mattype_asthenosphere) {
            ms.set_mattype(m, param.mat.mattype_asthenosphere);
            --elemmarkers[e][current_mt];
            ++elemmarkers[e][param.mat.mattype_asthenosphere];
        }
    }
}



void initial_temperature(const Param &param, const Variables &var,
                         double_vec &temperature, double_vec &radiogenic_source,
                         double &bottom_temperature, MarkerSet &ms, int_vec2D &elemmarkers, int_vec2D& markers_in_elem)
{
    switch(param.ic.temperature_option) {
    case 0:
        {
            const double age = param.ic.oceanic_plate_age_in_yr * YEAR2SEC;
            const MatProps &mat = *var.mat;
            const double diffusivity = mat.k(0) / mat.rho(0) / mat.cp(0); // thermal diffusivity of 0th element

            for (int i=0; i<var.nnode; ++i) {
                double w = -(*var.coord)[i][NDIMS-1] / std::sqrt(4 * diffusivity * age);
                temperature[i] = param.bc.surface_temperature +
                    (param.bc.mantle_temperature - param.bc.surface_temperature) * std::erf(w);
            }
            break;
        }
    case 1:
        {
            // Continental geotherm
            const double pi = 3.14159265358979323846;

            const int dens_c = param.mat.rho0[param.mat.mattype_continental_crust];
            const int dens_m = param.mat.rho0[param.mat.mattype_mantle];
            const double cond_c = param.mat.therm_cond[std::min(int(param.mat.therm_cond.size())-1, param.mat.mattype_continental_crust)];
            const double cond_m = param.mat.therm_cond[std::min(int(param.mat.therm_cond.size())-1, param.mat.mattype_mantle)];
            const double diff_m = cond_m/1000./dens_m;

            const double age = param.ic.continental_plate_age_in_yr * YEAR2SEC;
            const double hs = param.ic.radiogenic_heating_of_crust; 
            const double hr = param.ic.radiogenic_folding_depth;
            const double hc = param.ic.radiogenic_crustal_thickness;
            const double hl = param.ic.lithospheric_thickness;

            const double t_top = param.bc.surface_temperature;
            const double t_bot = param.bc.mantle_temperature;

            const double tr = dens_c * hs * hr*hr / cond_c * exp(1.-exp(-hc/hr));
            const double q_m = (t_bot - t_top - tr) / (hc / cond_c+(hl-hc) / cond_m);
            const double tm  = t_top + (q_m/cond_c) * hc + tr;
            const double tau_d = hl*hl / (pi*pi*diff_m);

            for (int i=0; i<var.nnode; ++i) {
                double y = -(*var.coord)[i][NDIMS-1];
                double tss;
                // steady state part
                if (y <= hc)
                    tss = t_top + (q_m/cond_c)*y + (dens_c*hs*hr*hr/cond_c) * exp(1.-exp(-y/hr));
                else 
                    tss = tm + (q_m/cond_m) * (y - hc);
                // time-dependent part
                double tt = 0.;
                double pp = -1.;
                double an;
                for (int k=1;k<101;k++) {
                    an = 1.*k;
                    pp = -pp;
                    tt = tt +pp/(an)*exp(-an*an*age/tau_d)*sin(pi*k*(hl-y)/hl);
                }

                temperature[i] = tss + 2./pi*(t_bot-t_top)*tt;

                if (temperature[i] > t_bot || y >= hl)
                    temperature[i] = t_bot;

                if (y == 0.)
                    temperature[i] = t_top;
            }            
            break;
        }
    case 2:
        {
            const int nlayer = param.ic.nhlayer;
            const double t_top = param.bc.surface_temperature;
            const double t_bot = param.bc.mantle_temperature;
            const double hr = param.ic.radiogenic_folding_depth;
            const int_vec& layer_mat = param.ic.radiogenic_heat_mat_in_layer;
            const double_vec& layer_bdy = param.ic.radiogenic_heat_boundry;
            const double_vec& mat_rho = param.mat.rho0;
            const double_vec& mat_cond = param.mat.therm_cond;
            const double_vec& mat_hp = param.mat.radiogenic_heat_prod;
            double qm;

            double_vec dT_layer_init(nlayer), thickness(nlayer);
            double_vec rho(nlayer), cond(nlayer), hp(nlayer), rhohp(nlayer);
            double total_thickness = layer_bdy[nlayer] - layer_bdy[0];
            double avg_cond = 0.;
            double dTh_sum = 0.;
            double dTc = 0.;

            for (int i=0;i<nlayer;i++) {
                int mat = layer_mat[i];
                if (mat_cond.size() == 1)
                    cond[i] = mat_cond[0];
                else
                    cond[i] = mat_cond[mat];
                if (mat_rho.size() == 1)
                    rho[i] = mat_rho[0];
                else
                    rho[i] = mat_rho[mat];
                if (mat_hp.size() == 1)
                    hp[i] = mat_hp[0];
                else
                    hp[i] = mat_hp[mat];

                rhohp[i] = hp[i] * rho[i];
                thickness[i] = layer_bdy[i+1] - layer_bdy[i];
                dT_layer_init[i] = dTh_sum;
                dTh_sum += hp[i]*rho[i]*hr*hr*(1-exp(-thickness[i]/hr)) / cond[i];
                avg_cond += thickness[i]/cond[i];
            }

            avg_cond = total_thickness/avg_cond;
            qm = (t_bot-t_top-dTh_sum) / total_thickness * avg_cond;

            for(int i=0;i<nlayer;i++) {
                dT_layer_init[i] += dTc;
                dTc += thickness[i] * qm / cond[i];
            }

            for (int i=0; i<var.nnode; ++i) {
                double y = -(*var.coord)[i][NDIMS-1];
                bool is_layer = false;
                for (int j=0;j<nlayer;j++) {
                    if (y >= layer_bdy[j] && y < layer_bdy[j+1]) {
                        // Temperature contribution (K) from H = H0 * exp(-depth_in_layer/hr).
                        // See Turcotte and Schubert, Geodynamics (2nd ed.).
                        double dTr = rhohp[j] * hr*hr *(1-exp(-(y-layer_bdy[j])/hr)) / cond[j];
                        temperature[i] = t_top + dT_layer_init[j] + qm * (y-layer_bdy[j]) / cond[j] + dTr;
                        is_layer = true;
                        break;
                    }
                }
                if (!is_layer) {
                    if (y >= layer_bdy[nlayer])
                        temperature[i] = t_bot;
                    else if (y <= layer_bdy[0])
                        temperature[i] = t_top;
                    else
                        printf("Error: temperature is not set for y=%f\n", y);
                }
            }
            // init rediogenic source in element
            for (int e=0; e<var.nelem; ++e) {
                ConstArrayIndirectAccessor coord = var.coord->view_const((*var.connectivity)[e]);
                double zcenter = 0;
                for (int j=0; j<NODES_PER_ELEM; ++j) {
                    zcenter += coord[j][NDIMS-1];
                }
                zcenter /= NODES_PER_ELEM;

                double y = -zcenter;
                bool is_layer = false;
                for (int k=0;k<nlayer;k++) {
                    if (y >= layer_bdy[k] && y < layer_bdy[k+1]) {
                        radiogenic_source[e] = hp[k] * exp(-(y-layer_bdy[k])/hr);
                        is_layer = true;
                        break;
                    }
                }

                if (!is_layer) {
                    if (y >= layer_bdy[nlayer])
                        radiogenic_source[e] = 0.;
                    else if (y <= layer_bdy[0])
                        radiogenic_source[e] = hp[0];
                    else
                        printf("Error: radiogenic source is not set for y=%f\n", y);
                }
            }
            break;
        }
    case 3:
        radiogenic_heat_and_adiabat(param, var, temperature, radiogenic_source, ms, elemmarkers, markers_in_elem);
        break;
    case 4:
    case 5:
        for (int n = 0; n < var.nnode; ++n) {
            const auto x = (*var.coord)[n];
            const double dx = (x[0]-param.ic.temperature_anomaly_xcenter)/param.ic.temperature_anomaly_xwidth;
            const double dz = (x[NDIMS-1]-param.ic.temperature_anomaly_zcenter)/param.ic.temperature_anomaly_zwidth;
            double r2 = dx*dx+dz*dz;
#ifdef THREED
            const double dy = (x[1]-param.ic.temperature_anomaly_ycenter)/param.ic.temperature_anomaly_ywidth;
            r2 += dy*dy;
#endif
            double t = param.ic.temperature_background;
            if (param.ic.temperature_option == 5)  // steady conduction across the layer
                t = param.bc.surface_temperature - (param.bc.mantle_temperature -
                    param.bc.surface_temperature) * x[NDIMS-1] / param.mesh.zlength;
            temperature[n] = t+param.ic.temperature_anomaly_amplitude*std::exp(-r2);
        }
        break;
    case 104:
        {
            // TODO: option 5 gives the same steady geotherm on z/zlength (round-off apart; it lacks the
            //   mesh-floor check below); move the option-104 cfgs to 5 and retire 104.
            // Linear geotherm on the fixed datum z = 0, anchored on the two Dirichlet z-boundary
            // values. It is the exact steady state of 1-D conduction between them, so a conduction
            // run with bc.has_bottom_temperature_bc starts AT equilibrium instead of relaxing into
            // it -- option 0's erf profile stops short of mantle_temperature at the base and the
            // BOUNDZ0 pin then drives a transient. It is also the profile
            // control.ref_pressure_option = 3 already assumes (see ref_pressure in matprops.cxx),
            // so the temperature field and the reference lithostat agree by construction.
            const double t_top = param.bc.surface_temperature;
            const double t_bot = param.bc.mantle_temperature;
            const double zl = param.mesh.zlength;

            double z_max = (*var.coord)[0][NDIMS-1], z_min = z_max;
            for (int i=1; i<var.nnode; ++i) {
                const double z = (*var.coord)[i][NDIMS-1];
                if (z > z_max) z_max = z;
                if (z < z_min) z_min = z;
            }
            // zl sets the gradient, so a mesh that does not reach -zlength rescales the whole
            // profile silently -- the one way this option is WRONG rather than approximate. An
            // external mesh file disagreeing with the cfg is the way it happens. Tolerance is
            // relative: a 20 km and a 3000 km domain cannot share an absolute epsilon.
            if (std::fabs(z_min + zl) > 1e-3 * zl)
                die(EXIT_CONFIG_VALUE, "ic.temperature_option = 104: the mesh floor is not at "
                                       "-mesh.zlength, so the geotherm would be silently rescaled");
            // A non-flat top is a DEGRADATION, not an error: those nodes start off the every-step
            // BOUNDZ1 surface pin and relax away. Report the size instead of dying on it.
            if (std::fabs(z_max) > 1e-3 * zl)
                std::cerr << "Warning: ic.temperature_option = 104 measures depth from z = 0, but the "
                          << "mesh top reaches z = " << z_max << " m, so the top row starts "
                          << std::fabs((t_bot - t_top) * z_max / zl)
                          << " K off bc.surface_temperature and relaxes through a transient.\n";

            const double dTdz = (t_bot - t_top) / zl;   // hoisted: no division per node
            for (int i=0; i<var.nnode; ++i)
                temperature[i] = t_top - dTdz * (*var.coord)[i][NDIMS-1];
            break;
        }
    case 91:
        read_external_temperature(param, var, *var.temperature);
        break;
    case 936:
        for (int i=0; i<var.nnode; ++i) {
            double x[NDIMS];
            for (int d=0; d<NDIMS; ++d) x[d] = (*var.coord)[i][d];
            temperature[i] = gwb_temperature(param, x);
        }
        break;
    default:
        die_error(EXIT_CONFIG_VALUE, "unknown ic.temperature_option: ", param.ic.temperature_option);
    }

    // Remeshing options 1 and 13 reset the rebuilt bottom nodes to this value, so take it
    // from the bottom nodes only: a hotter interior must not heat the bottom.
    double max_temp = 0.0;
    if (param.bc.has_bottom_temperature_bc)
        for (int n : *var.bnodes[iboundz0])
            temperature[n] = param.bc.mantle_temperature;
    for (int n : *var.bnodes[iboundz0])
        max_temp = std::max(max_temp, temperature[n]);
    bottom_temperature = max_temp;

    // Apply bottom temperature perturbations (rectangular and/or Gaussian)
    if (param.ic.bot_perturb_type != 0) {
        // Compute domain bounds from node coordinates (shared by all perturbation types)
        double x_min = (*var.coord)[0][0];
        double x_max = (*var.coord)[0][0];
        double z_bot = (*var.coord)[0][NDIMS-1];
        double z_top = (*var.coord)[0][NDIMS-1];
#ifdef THREED
        double y_min = (*var.coord)[0][1];
        double y_max = (*var.coord)[0][1];
#endif
        for (int i = 1; i < var.nnode; ++i) {
            double xi = (*var.coord)[i][0];
            double zi = (*var.coord)[i][NDIMS-1];
            if (xi < x_min) x_min = xi;
            if (xi > x_max) x_max = xi;
            if (zi < z_bot) z_bot = zi;
            if (zi > z_top) z_top = zi;
#ifdef THREED
            double yi = (*var.coord)[i][1];
            if (yi < y_min) y_min = yi;
            if (yi > y_max) y_max = yi;
#endif
        }
        double dx = x_max - x_min;
        double dz = z_top - z_bot;  // positive; z_bot < z_top (z negative-downward)
#ifdef THREED
        double dy = y_max - y_min;
#endif

        // Gaussian perturbation (type 1 or 3)
        if (param.ic.bot_perturb_type == 1 || param.ic.bot_perturb_type == 3) {
            double xc = param.ic.bot_gauss_x_center;
            double xw = param.ic.bot_gauss_x_width;
            double zc = param.ic.bot_gauss_z_center;
            double zw = param.ic.bot_gauss_z_width;
            for (int n = 0; n < var.nnode; ++n) {
                double x_norm = ((*var.coord)[n][0] - x_min) / dx;
                double z_norm = ((*var.coord)[n][NDIMS-1] - z_bot) / dz;
                double dxn = (x_norm - xc) / xw;
                double dzn = (z_norm - zc) / zw;
                double exp_arg = dxn*dxn + dzn*dzn;
#ifdef THREED
                double y_norm = ((*var.coord)[n][1] - y_min) / dy;
                double dyn = (y_norm - param.ic.bot_gauss_y_center) / param.ic.bot_gauss_y_width;
                exp_arg += dyn * dyn;
#endif
                temperature[n] += param.ic.bot_gauss_amplitude * exp(-0.5 * exp_arg);
            }
        }

        // Rectangular box perturbation (type 2 or 3)
        // Mimics FLAC temp_per box: step-function anomaly in ix=[x1,x2], iy=[z1,z2]
        if (param.ic.bot_perturb_type == 2 || param.ic.bot_perturb_type == 3) {
            double rx1 = param.ic.bot_rect_x1;
            double rx2 = param.ic.bot_rect_x2;
            double rz1 = param.ic.bot_rect_z1;
            double rz2 = param.ic.bot_rect_z2;
            for (int n = 0; n < var.nnode; ++n) {
                double x_norm = ((*var.coord)[n][0] - x_min) / dx;
                double z_norm = ((*var.coord)[n][NDIMS-1] - z_bot) / dz;
                bool in_box = (x_norm >= rx1 && x_norm <= rx2 && z_norm >= rz1 && z_norm <= rz2);
#ifdef THREED
                double y_norm = ((*var.coord)[n][1] - y_min) / dy;
                in_box = in_box && (y_norm >= param.ic.bot_rect_y1 && y_norm <= param.ic.bot_rect_y2);
#endif
                if (in_box) temperature[n] += param.ic.bot_rect_amplitude;
            }
        }
    }
}

