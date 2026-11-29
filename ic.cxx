#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <sstream>

#include "constants.hpp"
#include "parameters.hpp"
#include "matprops.hpp"
#include "markerset.hpp"

#include "ic-read-temp.hpp"
#include "gwb.hpp"
#include "ic.hpp"
#include "geometry.hpp"
#include "utils.hpp"

namespace {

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
    double depth = 0;
    for (int i = 0; i < var.nnode; ++i)
        depth = std::max(depth, -elevation(param, (*var.coord)[i]));
    if (depth > prem_max_depth) {
        std::ostringstream msg;
        msg << std::setprecision(10) << "control.ref_pressure_option " << param.control.ref_pressure_option
            << " takes the PREM table, which ends at " << prem_max_depth << " m depth, but the mesh reaches "
            << depth << " m. Use a shallower mesh or control.ref_pressure_option 0.";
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
    double rho = var.mat->rho(0);
    double ks = var.mat->bulkm(0);

    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector
    for (int e=0; e<var.nelem; ++e) {
        ConstArrayIndirectAccessor coord = var.coord->view_const((*var.connectivity)[e]);
        double center[NDIMS] = {};
        for (int i=0; i<NODES_PER_ELEM; ++i) {
            for (int d=0; d<NDIMS; ++d)
                center[d] += coord[i][d];
        }
        for (int d=0; d<NDIMS; ++d)
            center[d] /= NODES_PER_ELEM;
        const double zcenter = elevation(param, center);

        double p = ref_pressure(param, zcenter);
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

    compensation_pressure = ref_pressure(param, -param.mesh.zlength);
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
            stress[e][i] = -(p + loading_zz)*lame/(lame + 2 * mu); // sigzz
            strain[e][i] = 0.0; // e_xx, e_yy = 0
        }
        }

        old_mean_stress[e] = trace(stress[e])/NDIMS; 
            
        if (param.mat.is_plane_strain)
            stressyy[e] = -(p + loading_zz)*lame/(lame + 2 * mu); 
#endif

    }

    compensation_pressure = ref_pressure(param, -param.mesh.zlength);
}

// Function to check if a node is a boundary node
inline bool is_boundary_node_for_pp(const int n, const Variables &var) {
    int boundary_types[6] = {BOUNDX0, BOUNDX1, BOUNDY0, BOUNDY1, BOUNDZ0, BOUNDZ1};
    for (int i = 0; i < 6; ++i) {
        if (((*var.bcflag)[n] & boundary_types[i]) && (var.hbc_types[i] == 1)) {
            return true;
        }
    }
    return false;
}

void initial_hydrostatic_state(const Param &param, const Variables &var,
                               double_vec &ppressure, double_vec &dppressure)
{
    // Check if gravity is enabled
    if (param.control.gravity == 0) {
        return;
    }

    // Hydrostatic condition for pressure calculation
    double rho_fluid = var.mat->rho_fluid(0);
    rho_fluid = 1000.0; // Assuming a standard fluid density (e.g., water)
    double gravity = param.control.gravity; // Gravitational acceleration
    double loading = param.ic.excess_pore_pressure;
    double ks = var.mat->bulkm(0);
    double mu = var.mat->shearm(0);
    double lame = ks - (2.0 / 3.0) * mu;
    double alpha_c = var.mat->alpha_biot(0);
    double phi = var.mat->phi(0);
    double beta_w = var.mat->beta_fluid(0);
    double skempton = 1.0/(phi * beta_w * (lame + 2 * mu) / (alpha_c + phi - phi*alpha_c) + alpha_c);
    // skempton = 1.0;
    
    // Loop over all nodes
    for (int i = 0; i < var.nnode; ++i) {
        // Get the z-coordinate (depth) of the current node
        ConstArrayAccessor coord = (*var.coord)[i];
        double z = coord[NDIMS - 1];

        // Calculate hydrostatic pressure at the node: p = rho * g * z 
        // positive for compression (sign is opposite to soild matrix) because measurement of groundwater is postive when stress is negative.
        // if(z >= 0)
        // {
        //     ppressure[i] = 0.0;
        
        // }
        // else
        // {
        //     ppressure[i] = -1.0 * rho_fluid * gravity * z + skempton * loading;
        // }

        ppressure[i] = -1.0 * rho_fluid * gravity * z;

        // Add excess pore pressure for non-boundary nodes
        if (!is_boundary_node_for_pp(i, var)) ppressure[i] += skempton * loading;
        
        // Initialize pressure change (dppressure) to zero
        dppressure[i] = 0.0;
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

    // In a 2D sector the zone is laid out as in a box over the arc: x is the distance along the top
    // surface from the angle_min side, xlength that arc's length, and z the elevation.
    const bool sector = NDIMS == 2 && param.mesh.geometry_option != 0;
    const double half_arc = 0.5 * sector_span(param.mesh) * DEG2RAD * param.mesh.outer_radius;
    const double xlength = sector ? 2 * half_arc : param.mesh.xlength;
    // A full annulus has no ends: each point is also tried one circumference along and takes the
    // larger value, that of its nearest image for a Gaussian zone across angle_min.
    const int nimage = is_full_annulus(param.mesh) ? 1 : 0;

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
        weakzone_center[0] = param.ic.weakzone_xcenter * xlength;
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
        weakzone_center[0] = param.ic.weakzone_xcenter * xlength;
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
        weakzone_center[0] = param.ic.weakzone_xcenter * xlength;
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
        weakzone_center[0] = param.ic.weakzone_xcenter * xlength;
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
            xc[i] = param.ic.weakzone_segments_xcenter[i] * xlength;
            zc[i] = -param.ic.weakzone_segments_zcenter[i] * param.mesh.zlength;
        }
        double_vec xmin_seg(n), xmax_seg(n);
        for (int i = 0; i < n; ++i) {
            xmin_seg[i] = param.ic.weakzone_segments_x_min[i] * xlength;
            xmax_seg[i] = param.ic.weakzone_segments_x_max[i] * xlength;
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
        std::cerr << "Error: unknown weakzone_option: " << param.ic.weakzone_option << '\n';
        die(EXIT_CONFIG_VALUE);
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
        if (sector) {
            const double x = half_arc +
                             along_surface(param.mesh.outer_radius, middle_angle(param), center);
            center[NDIMS-1] = elevation(param, center);
            center[0] = x;
        }

        bool in_zone = false;
        double value = 0;
        for (int k=-nimage; k<=nimage; ++k) {
            double p[NDIMS];
            for (int d=0; d<NDIMS; ++d) p[d] = center[d];
            p[0] += k * xlength;
            if (weakzone->contains(p)) {
                const double v = weakvalue->contains(p);
                if (!in_zone || v > value) value = v;
                in_zone = true;
            }
        }
        if (in_zone)
            plstrain[e] = param.ic.weakzone_plstrain * value;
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
        const double zPotT = param.bc.mantle_temperature * exp(param.control.gravity * z * 4e-8);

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
                double w = -elevation(param, (*var.coord)[i]) / std::sqrt(4 * diffusivity * age);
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
                double y = -elevation(param, (*var.coord)[i]);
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
                double y = -elevation(param, (*var.coord)[i]);
                bool is_layer = false;
                for (int j=0;j<nlayer;j++) {
                    if (y >= layer_bdy[j] && y < layer_bdy[j+1]) {
                        // from book "Geodymanics Second Edition" by Turcotte and Schubert
                        // heat flux generated by radiogenic heat production
                        // with H = H0 * exp(-z_in_layer/hr)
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
                double center[NDIMS] = {};
                for (int j=0; j<NODES_PER_ELEM; ++j) {
                    for (int d=0; d<NDIMS; ++d)
                        center[d] += coord[j][d];
                }
                for (int d=0; d<NDIMS; ++d)
                    center[d] /= NODES_PER_ELEM;

                double y = -elevation(param, center);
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
    case 90:
        read_external_temperature_from_comsol(param, var, *var.temperature);
        break;
    case 936:
        for (int i=0; i<var.nnode; ++i) {
            double x[NDIMS];
            for (int d=0; d<NDIMS; ++d) x[d] = (*var.coord)[i][d];
            temperature[i] = gwb_temperature(param, x);
        }
        break;
    default:
        std::cout << "Error: unknown ic.temperature option: " << param.ic.temperature_option << '\n';
        die(EXIT_CONFIG_VALUE);
    }

    // A held bottom starts at its value, which the profiles above need not reach there.
    if (param.bc.has_bottom_temperature)
        for (int i=0; i<var.nnode; ++i)
            if ((*var.bcflag)[i] & BOUNDZ0) temperature[i] = param.bc.mantle_temperature;

    double max_temp = 0.0;
    for (int i=0; i<var.nnode; ++i)
        if (temperature[i] > max_temp) max_temp = temperature[i];
    bottom_temperature = max_temp;
}

