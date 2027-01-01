#include <cstdio>
#include <memory>
#include <iostream>
#include <limits>

#include "constants.hpp"
#include "parameters.hpp"
#include "bc.hpp"
#include "matprops.hpp"
#include "field_table.hpp"
#include "fields.hpp"
#include "geometry.hpp"
#include "mpi_simulation.hpp"
#include "hydraulics.hpp"
#include "rheology.hpp"
#include "utils.hpp"
#include "point_sources.hpp"

// Nodal point-source fields, sized to the current mesh.
static void allocate_source_fields(const Param &param, Variables &var)
{
    const int n = var.nnode;
    delete var.fluid_point_source;
    var.fluid_point_source = param.fluid_point_sources.enabled ? new double_vec(n,0) : nullptr;
    delete var.heat_source;
    var.heat_source = param.heat_point_sources.enabled ? new double_vec(n,0) : nullptr;
    delete var.injected_volume_rate;
    delete var.injected_heat_rate;
    var.injected_volume_rate = param.fluid_point_sources.temperature.empty() ? nullptr : new double_vec(n,0);
    var.injected_heat_rate = param.fluid_point_sources.temperature.empty() ? nullptr : new double_vec(n,0);
}

static void allocate_pore_fields(const Param &param, Variables &var, bool saved_structure)
{
    const int n = var.nnode;
    const int e = var.nelem;

    allocate_hydraulic_state(var);
    if (param.control.fluid_mass_option == 1) {
        var.fluid_reference_temperature = param.bc.surface_temperature;
        var.fixed_stress_buffer = new double_vec(n,0);
        var.solid_mass = new double_vec(n,0);
        var.solid_capacity = new double_vec(n,0);
        var.pending_temperature = new double_vec(n,0);
        if (has_temperature_transport(param)) {
            var.energy_balance = new double_vec(6,0);
            var.split_energy_balance.assign(2,0);
        }
        var.fluid_balance->assign(6,0);
    }
    allocate_source_fields(param, var);
    if (!var.porosity) initialize_porosity(param, var);
    if (std::any_of(param.mat.dual_porosity_exchange.begin(), param.mat.dual_porosity_exchange.end(),
                    [](double h) { return h > 0; }))
        var.matrix_pressure = new double_vec(e, 0);
    if (param.control.has_thermal_pressurization ||
        (param.control.porosity_evolution_option && param.control.fluid_mass_option == 0 &&
         has_temperature_transport(param)))
        var.old_temperature = new double_vec(var.nnode);
    if (param.control.has_shear_heating) {
        var.shear_heating_rate = new double_vec(e, 0);
        var.pending_shear_heat = new double_vec(e, 0);
    }
    if (param.control.porosity_evolution_option)
        var.pore_strain = new double_vec(e, 0);
    if (saved_structure || param.control.porosity_evolution_option == 2 || !param.mat.critical_state_porosity.empty())
        var.structural_porosity = new double_vec(e,0);
    if (param.control.porosity_evolution_option &&
        std::find(param.ic.porosity.begin(),param.ic.porosity.end(),0.) != param.ic.porosity.end()) {
        var.new_porosity_at_vertex = new double_vec(e*NODES_PER_ELEM,0);
        var.water_saturation_in_new_pores = new double_vec(n,0);
    }
    if (std::any_of(param.mat.pore_recovery_time.begin(), param.mat.pore_recovery_time.end(),
                    [](double t) { return t > 0; })) {
        var.recoverable_dilation = new double_vec(e,0);
        var.pore_closure_strain = new double_vec(e,0);
    }
}

static void allocate_plastic_content(const Param &param, Variables &var)
{
    const int e = var.nelem;
    if (param.control.has_hydraulic_diffusion && param.control.has_poroelastic_pressure_feedback &&
        (param.mat.rheol_type & MatProps::rh_plastic) &&
        (!var.mat->has_partial_saturation || var.fixed_stress_buffer)) {
        for (int m = 0; m < param.mat.nmat; ++m) {
            if (param.ic.porosity[m] > 0 && (param.mat.biot_coeff[m] != param.mat.failure_pressure_coeff[m] ||
                (!param.mat.frames.empty() && param.mat.frames[m].porosity_at_zero_stiffness > 0))) {
                var.plastic_pore_content = new double_vec(e, 0);
                var.pending_plastic_pore_content = new double_vec(e, 0);
                break;
            }
        }
    }
}

void allocate_variables(const Param &param, Variables& var, bool saved_structure)
{
    const int n = var.nnode;
    const int e = var.nelem;

    var.volume = new double_vec(e);
    var.volume_n = new double_vec(n);

    var.mass = new double_vec(n);
    var.tmass = new double_vec(n);
    var.ymass = new double_vec(n);
    var.edvoldt = new double_vec(e);

    allocate_pore_fields(param, var, saved_structure);

    {
        // these fields are reallocated during remeshing interpolation
        var.stress = new tensor_t(e, 0);
        var.stressyy = new double_vec(e, 0);
        var.volume_old = new double_vec(e); // for dv remeshing interpolation
        var.temperature = new double_vec(n);
        var.coord0 = new array_t(n);
        var.plstrain = new double_vec(e);
        var.delta_plstrain = new double_vec(e);
        var.plstrain_remesh = new double_vec(e);
        var.vel = new array_t(n, 0);
        var.strain = new tensor_t(e, 0);
        var.radiogenic_source = new double_vec(e, 0);
        var.dyn_fric_coeff = new double_vec(e);
        var.state_variable = new double_vec(e);

    }

    var.ntmp = new double_vec(n);
    var.dpressure = new double_vec(e, 0);
    var.ref_pressure_e = new double_vec(e, 0);

    var.viscosity = new double_vec(e,param.mat.visc_max);

    var.force = new array_t(n, 0);
    var.force_residual = new array_t(n, 0);
    if (param.control.has_PT) var.PT_force_residual_valid = false;
    if (param.control.has_highpass_damping) var.vel_highpass_mean = new array_t(n, 0);

    var.strain_rate = new tensor_t(e, 0);

    if (var.recoverable_dilation || var.structural_porosity || var.new_porosity_at_vertex)
        var.plastic_volume_strain_increment = new double_vec(e,0);
    var.mat = new MatProps(param, var);
    MARK_CALL(var);
    allocate_plastic_content(param, var);

    var.tmp_result = new elem_cache(e);
    var.etmp = new double_vec(e);
    var.etmp_int = new int_vec(e);
}


void reallocate_tmp(const Param& param, Variables& var)
{
    const int n = var.nnode;
    const int e = var.nelem;

    renew(var.ntmp, n);

    renew(var.tmp_result, e);
    renew(var.etmp, e);
    renew(var.etmp_int, e);
}


void reallocate_variables(const Param& param, Variables& var)
{
    const int n = var.nnode;
    const int e = var.nelem;

    if (var.fixed_stress_buffer) {
        var.fixed_stress_buffer->resize(n);
        var.solid_mass->resize(n);
        var.solid_capacity->resize(n);
        var.pending_temperature->resize(n);
    }

    renew(var.volume_n, n);

    renew(var.mass, n);
    renew(var.tmass, n);

    reset_hydraulic_assembly(param, var);
    allocate_source_fields(param, var);
    renew(var.ymass, n);
  
    renew(var.edvoldt, e);
    if (var.pore_closure_strain) var.pore_closure_strain->assign(e, 0.0);


    renew(var.dpressure, e, 0);
    renew(var.ref_pressure_e, e, 0);
    renew(var.viscosity, e,param.mat.visc_max);
    renew(var.force, n, 0);

    renew(var.force_residual, n, 0);
    if (param.control.has_PT) var.PT_force_residual_valid = false;

    renew(var.strain_rate, e, 0);

    // The prescribed-slip band belongs to the old mesh; the next step that applies slip
    // selects it again on this one (prepare_prescribed_slip).
    delete var.slip_eigenstrain;
    var.slip_eigenstrain = nullptr;

    // var.stress and var.stressyy are NOT reallocated here: the NN interpolation
    // already swapped in remapped copies sized to the new mesh, which
    // spr_node_to_elem reads before overwriting with the SPR average.

    // The property cache needs the new marker counts and the new strain-rate array.
    renew(var.mat, param, var);
    MARK_CALL(var);

}


namespace {
struct ThermalOperator {
    double row[NODES_PER_ELEM][NODES_PER_ELEM];
};

// Galerkin transport with symmetric graph diffusion for advection; rows sum
// to zero. Zero flow retains ordinary Galerkin conduction on obtuse elements.
#pragma acc routine seq
void thermal_transport_operator(const Param &param, const Variables &var, int e,
                                double a[NODES_PER_ELEM][NODES_PER_ELEM])
{
    double g[NDIMS][NODES_PER_ELEM];
    get_shape_gradients(var, e, g);
    double q[NDIMS];
    hydraulic_element_flux(param, var, e, q, g);
    const double kv = param.control.has_thermal_diffusion ? var.mat->k(e)*(*var.volume)[e] : 0;
    const double cv = var.mat->rho_fluid_reference()*var.mat->cp_fluid()*
        (*var.volume)[e]/NODES_PER_ELEM;
    const auto* shape = kv != 0 && var.mat->has_conductivity_shape
        ? &var.mat->conductivity_shape_at(e) : nullptr;
    const bool tensor = shape && shape->anisotropic;
    double c[NODES_PER_ELEM];  // lumped advection; the same for every test node
    for (int j = 0; j < NODES_PER_ELEM; ++j) {
        c[j] = 0;
        for (int d = 0; d < NDIMS; ++d) c[j] += cv*q[d]*g[d][j];
        double projected[NDIMS];
        if (tensor) {
            double gradient[NDIMS];
            for (int d = 0; d < NDIMS; ++d) gradient[d] = g[d][j];
            shape->apply(gradient, kv, projected);
        }
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            a[i][j] = c[j];
            for (int d = 0; d < NDIMS; ++d)
                a[i][j] += tensor ? g[d][i]*projected[d] : kv*g[d][i]*g[d][j];
        }
    }
    for (int i = 0; i < NODES_PER_ELEM; ++i)
        for (int j = i+1; j < NODES_PER_ELEM; ++j) {
            // Low-order graph diffusion (Kuzmin and Turek, 2002), limited to
            // the positive coupling added by advection.
            const double diffusion = std::max(0.0, std::min(std::max(a[i][j], a[j][i]),
                                                            std::max(c[i], c[j])));
            a[i][j] -= diffusion; a[j][i] -= diffusion;
            a[i][i] += diffusion; a[j][j] += diffusion;
        }
}
} // namespace

#pragma acc routine seq
static double temperature_boundary_at_node(const Param &param, const Variables &var, int side, int node)
{
    const double reference_temperature = thermal_boundary_value(param, side);
    if (!param.bc.tbc_adiabatic[side] || param.control.gravity == 0.) return reference_temperature;

    // A shared boundary node has one material adiabat across its incident fixed faces.
    uint face_flag = 0;
    for (int i = 0; i < nbdrytypes_hydro; ++i)
        if (param.bc.tbc[i] == 1 && param.bc.tbc_adiabatic[i]) face_flag |= 1u << i;
    face_flag &= (*var.bcflag)[node];
    const int count = var.support.size(node);
    const int *elements = var.support.patch(node);
    const int *corners = var.support.local(node);
    double measure = 0., gradient = 0.;
    // Use the exterior facets touching this node, with the same facet measure
    // as the lumped P1 boundary mass. A facet shared by two cells is interior
    // even when all its corners lie on a curved boundary.
    for (int k = 0; k < count; ++k) {
        const int e = elements[k];
        const auto cell = (*var.connectivity)[e];
        for (int f = 0; f < FACETS_PER_ELEM; ++f) {
            int nodes[NODES_PER_FACET];
            uint flags = face_flag;
            bool includes_node = false;
            for (int j = 0; j < NODES_PER_FACET; ++j) {
                const int corner = j + (j >= f); // facet f omits corner f
                includes_node |= corner == corners[k];
                nodes[j] = cell[corner];
                flags &= (*var.bcflag)[nodes[j]];
            }
            if (!includes_node || !flags) continue;
            bool exterior = true;
            for (int q = 0; q < count && exterior; ++q) {
                if (q == k) continue;
                const auto other = (*var.connectivity)[elements[q]];
                int common = 0;
                for (int j = 0; j < NODES_PER_FACET; ++j)
                    for (int i = 0; i < NODES_PER_ELEM; ++i)
                        common += other[i] == nodes[j];
                exterior = common != NODES_PER_FACET;
            }
            if (!exterior) continue;
            const double area = compute_facet_measure(var.coord->view_const(nodes));
            measure += area;
            gradient += area * adiabatic_gradient(var.mat->alpha_solid(e), param.control.gravity,
                                                   var.mat->specific_heat(e,reference_temperature));
        }
    }
    return adiabatic_temperature(reference_temperature, param.bc.tbc_reference_depth[side],
                                 gradient / measure, (*var.coord)[node][NDIMS-1]);
}

#pragma acc routine seq
bool prescribed_temperature(const Param &param, const Variables &var, int n, double &value)
{
    if (!param.bc.has_nondefault_temperature_boundary && !param.control.has_thermal_diffusion &&
        !param.control.has_darcy_heat_advection) return false;
    const uint flags = (*var.bcflag)[n];
    for (int i = 0; i < nbdrytypes_hydro; ++i)
        if (param.bc.tbc[i] == 1 && (flags & (1u << i))) {
            value = temperature_boundary_at_node(param, var, i, n);
            return true;
        }
    return false;
}

void validate_temperature_bcs(const Param &param, const Variables &var, double_vec *temperature)
{
    if (!param.bc.has_nondefault_temperature_boundary) return;
    for (int n = 0; n < var.nnode; ++n) {
        const uint flags = (*var.bcflag)[n];
        bool fixed = false;
        double value = 0;
        for (int i = 0; i < nbdrytypes_hydro; ++i) {
            if (param.bc.tbc[i] != 1 || !(flags & (1u << i))) continue;
            const double next = temperature_boundary_at_node(param, var, i, n);
            if (!std::isfinite(next) || (fixed && std::abs(next-value) > 1e-12*std::max(1.0, std::abs(value))))
                die(EXIT_CONFIG_VALUE, "Intersecting temperature boundaries require equal finite values.");
            fixed = true; value = next;
        }
        if (fixed && temperature) (*temperature)[n] = value;
    }
}

// Stops when an assembled point source reaches a fixed-temperature node or,
// with check_capacity, a node without positive heat capacity. A point deposits
// only on the nodes of its owner element.
static void check_point_source_nodes(const Param &param, const Variables &var,
                                     const Injection &injection, const PointSourceOwners &owners,
                                     const double_vec &source, bool check_capacity, const char *message)
{
    for (int p = 0; p < injection.num_points; ++p) {
        const int e = mpi_local_element(var, owners.element[p]);
        if (e < 0) continue;
        ConstConnAccessor conn = (*var.connectivity)[e];
        for (int i = 0; i < NODES_PER_ELEM; ++i) {
            const int n = conn[i];
            double prescribed = 0;
            if (source[n] != 0 &&
                (prescribed_temperature(param, var, n, prescribed) ||
                 (check_capacity && !((*var.tmass)[n] > 0 && std::isfinite((*var.tmass)[n])))))
                die(EXIT_RUNTIME_LOOKUP, message);
        }
    }
}

// Volumetric heat capacity of the injected fluid.
static double inflow_capacity(const Param &param)
{
    return param.mat.fluid_rho0 * param.mat.fluid_heat_capacity;
}

// Fluid injected at a prescribed temperature over [start, stop]: the nodal
// injected volume rate Q_n and its temperature-weighted sum. Extraction leaves
// at the local temperature, which the advective transport already carries, so
// extracting points are left out.
static void assemble_inflow(const Param &param, const Variables &var, double start, double stop,
                            bool peak_rate = false)
{
    const Injection &source = param.fluid_point_sources;
    double_vec injecting(source.num_points);
    for (int p = 0; p < source.num_points; ++p) {
        injecting[p] = source.rate[p] > 0 ? 1.0 : 0.0;
    }
    assemble_point_sources(source, var.fluid_points, var, var.time, start, stop, *var.injected_volume_rate, nullptr, &injecting, peak_rate,
                           peak_rate ? nullptr : var.injected_heat_rate, peak_rate ? nullptr : &source.temperature);
}

// Keep the Darcy matrix out of the pure conduction kernel.
template <bool advect>
static double temperature_step_limit(const Param &param, const Variables &var, elem_cache &work,
                                     ThermalOperator *prepared)
{
    // Absolute element rows bound the assembled lumped transport operator.
    // Half the forward-Euler spectral bound leaves a stability margin.
    // These kernels run off the async queue: let it finish with work and the
    // masses first.
    #pragma acc wait
    const int mpi_ee = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(param, var, work) firstprivate(mpi_ee, prepared)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(mpi_ee) deviceptr(prepared)
    for (int e = 0; e < mpi_ee; ++e) {
        if constexpr (advect) {
            double a[NODES_PER_ELEM][NODES_PER_ELEM];
            thermal_transport_operator(param, var, e, a);
            for (int i = 0; i < NODES_PER_ELEM; ++i) {
                double row = 0;
                for (int j = 0; j < NODES_PER_ELEM; ++j) {
                    row += std::abs(a[i][j]);
                    if (prepared) prepared[e].row[i][j] = a[i][j];
                }
                work[e][i] = row;
            }
            continue;
        }
        double g[NDIMS][NODES_PER_ELEM];
        get_shape_gradients(var, e, g);
        const double kv = var.mat->k(e)*(*var.volume)[e];
        const auto& shape = var.mat->conductivity_shape_at(e);
        for (int i = 0; i < NODES_PER_ELEM; ++i)
            work[e][i] = kv * shape.row_sum(g, i);
    }
    // Ghost elements take their rows from the ranks that own them.
    mpi_sync(var, work, MpiEntity::Element, NODES_PER_ELEM);
    // Injected fluid relaxes the node towards its temperature at rate rho_f c_f Q_n.
    const double capacity = var.injected_volume_rate ? inflow_capacity(param) : 0.0;
    return nodal_step_limit(var, work, *var.tmass, std::numeric_limits<double>::max(),
                            var.injected_volume_rate, capacity);
}

double nodal_step_limit(const Variables &var, const elem_cache &work, const double_vec &mass,
                        double limit, const double_vec *inflow, double capacity)
{
    const int mpi_ne = mpi_node_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, work, mass) firstprivate(inflow, capacity, mpi_ne) reduction(min:limit)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(mpi_ne) copy(limit)
    for (int n = 0; n < mpi_ne; ++n) {
        double row = 0;
        const int *patch = var.support.patch(n), *local = var.support.local(n);
        for (int k = 0; k < var.support.size(n); ++k) row += work[patch[k]][local[k]];
        if (inflow) row += capacity * (*inflow)[n];
        if (row > 0 && mass[n] > 0)
            reduce_minimum(&limit, mass[n] / row);
    }
    #pragma acc wait
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) var.mpi->minimum(&limit, 1);
#endif
    return limit;
}

static double prepare_heat_sources(const Param &param, const Variables &var, double dt, double time)
{
    if (param.heat_point_sources.enabled) {
        assemble_point_sources(param.heat_point_sources, var.heat_points, var, var.time,
                               time - dt, time, *var.heat_source);
        check_point_source_nodes(param, var, param.heat_point_sources, var.heat_points, *var.heat_source, true,
                                 "A heat point source reaches a fixed-temperature node or nonpositive heat capacity.");
    }
    const double inflow_heat_capacity = var.injected_volume_rate ? inflow_capacity(param) : 0.0;
    if (var.injected_volume_rate) {
        assemble_inflow(param, var, time-dt, time);
        check_point_source_nodes(param, var, param.fluid_point_sources, var.fluid_points, *var.injected_volume_rate, false,
                                 "Fluid injected at a temperature reaches a fixed-temperature node.");
    }
    return inflow_heat_capacity;
}

template <bool advect>
static void temperature_step(const Param &param, const Variables &var,
                             double_vec &temperature, elem_cache &tmp_result,
                             double dt, double time, const ThermalOperator *prepared,
                             double fine_height = 0.)
{
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const double inflow_heat_capacity = prepare_heat_sources(param, var, dt, time);
    const double *height = fine_height > 0 ? var.local_step.element_height.data() : nullptr;
    PROFILE_RANGE(__FUNCTION__);
#ifndef ACC
    #pragma omp parallel default(none) shared(param,var,temperature,tmp_result) firstprivate(mpi_eb,mpi_ee,dt,inflow_heat_capacity,prepared,height,fine_height)
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,fine_height) deviceptr(prepared,height)
        for (int e=mpi_eb; e<mpi_ee;e++) {
            // Reuse the entire slow simplex flux on the second half.
            if (height && height[e] >= fine_height) continue;
            // Each element contributes heat leaving each node minus its sources.
            ConstConnAccessor conn = (*var.connectivity)[e];
            ElemCacheAccessor heat_residual = tmp_result[e];
            const bool transport_heat = param.control.has_thermal_diffusion || advect;
            double source_power_per_node = transport_heat ?
                (*var.radiogenic_source)[e] * (*var.volume)[e] * var.mat->rho(e) / NODES_PER_ELEM : 0;
            if (var.mat->use_saturated_heat_capacity) source_power_per_node *= 1-var.mat->phi(e);
            // Integrate the previous accepted energy, not its old power times
            // this step's possibly different dt. Each substep consumes its share.
            if (var.pending_shear_heat)
                source_power_per_node += (*var.pending_shear_heat)[e] / (NODES_PER_ELEM * var.dt);
            if (!transport_heat) {
                for (int i = 0; i < NODES_PER_ELEM; ++i) heat_residual[i] = -source_power_per_node;
                continue;
            }
            if constexpr (advect) {
                double transport[NODES_PER_ELEM][NODES_PER_ELEM];
                if (!prepared) thermal_transport_operator(param, var, e, transport);
                for (int i=0; i<NODES_PER_ELEM; ++i) {
                    double value = -source_power_per_node;
                    for (int j = 0; j < NODES_PER_ELEM; ++j) {
                        const double entry = prepared ? prepared[e].row[i][j] : transport[i][j];
                        value += entry*temperature[conn[j]];
                    }
                    heat_residual[i] = value;
                }
                continue;
            }
            const double kv = var.mat->k(e)*(*var.volume)[e];
            const auto* shape = var.mat->has_conductivity_shape ? &var.mat->conductivity_shape_at(e) : nullptr;
            if (shape && shape->anisotropic) {
                double g[NDIMS][NODES_PER_ELEM], gradient[NDIMS] = {}, flux[NDIMS];
                get_shape_gradients(var, e, g);
                const double t0 = temperature[conn[0]];
                for (int j = 1; j < NODES_PER_ELEM; ++j) {
                    const double delta = temperature[conn[j]] - t0;
                    for (int d = 0; d < NDIMS; ++d) gradient[d] += g[d][j]*delta;
                }
                shape->apply(gradient, kv, flux);
                for (int i = 0; i < NODES_PER_ELEM; ++i) {
                    double diffusion = 0;
                    for (int d = 0; d < NDIMS; ++d) diffusion += g[d][i]*flux[d];
                    heat_residual[i] = diffusion - source_power_per_node;
                }
                continue;
            }
#ifdef THREED
            double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
            double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdz);
#endif
            for (int i=0; i<NODES_PER_ELEM; ++i) {
                double diffusion = 0.;
                for (int j=0; j<NODES_PER_ELEM; ++j) {
#ifdef THREED
                    diffusion += (shpdx[i] * shpdx[j] + \
                                shpdy[i] * shpdy[j] + \
                                shpdz[i] * shpdz[j]) * temperature[conn[j]];
#else
                    diffusion += (shpdx[i] * shpdx[j] + \
                                shpdz[i] * shpdz[j]) * temperature[conn[j]];
#endif
                }
                heat_residual[i] = diffusion * kv - source_power_per_node;
            }
        }

        // Update interior nodes while remote element contributions arrive.
        // The second pass uses those contributions at partition boundaries.
#if !defined(ACC) && defined(USEMPI)
        #pragma omp master
#endif
        {
            mpi_begin_gather(var,tmp_result,NODES_PER_ELEM);
        }
#if !defined(ACC) && defined(USEMPI)
        #pragma omp barrier
#endif
        const int passes=mpi_gather_passes(var);
        for(int pass=0;pass<passes;++pass) {
            if(pass==1) {
#if !defined(ACC) && defined(USEMPI)
                #pragma omp master
#endif
                mpi_finish_gather(var);
#if !defined(ACC) && defined(USEMPI)
                #pragma omp barrier
#endif
            }
            const MpiNodeRows rows=mpi_gather_nodes(var,pass);
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(rows, dt, inflow_heat_capacity)
            for(int row=0;row<rows.count;++row) {
                const int n=rows.ids?rows.ids[row]:row;
                double fixed_temperature = 0;
                if (prescribed_temperature(param, var, n, fixed_temperature))
                    temperature[n] = fixed_temperature;
                else {
                    double net_heat_outflow = 0;

                    // Sum the element rows through the node's support patch (element, local index).
                    const int npatch = var.support.size(n);
                    const int* patch = var.support.patch(n);
                    const int* local_nodes = var.support.local(n);
                    for (int k=0; k<npatch; ++k)
                        net_heat_outflow += tmp_result[patch[k]][local_nodes[k]];
                    if (param.heat_point_sources.enabled) net_heat_outflow -= (*var.heat_source)[n];
                    // Injected enthalpy relative to the node: rho_f c_f (sum Q T_in - T sum Q).
                    if (var.injected_volume_rate)
                        net_heat_outflow -= inflow_heat_capacity *
                            ((*var.injected_heat_rate)[n] - temperature[n] * (*var.injected_volume_rate)[n]);
                    temperature[n] -= dt * net_heat_outflow / (*var.tmass)[n];
                }
            }
        }
    }
}

int explicit_substeps(double dt, double limit, const char *message)
{
    const double count = std::ceil(dt / limit);
    if (!std::isfinite(count) || count > std::numeric_limits<int>::max())
        die(EXIT_RUNTIME_RESOURCE, message);
    return std::max(1, static_cast<int>(count));
}

void update_temperature(const Param &param, const Variables &var,
                        double_vec &temperature, elem_cache &work)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Temperature, var, 0.0)) return;
#endif
    if (var.old_temperature) *var.old_temperature = temperature;
    int steps = 1;
    const bool advect_heat = param.control.has_darcy_heat_advection;
    const bool check_fixed_conduction = param.control.has_thermal_diffusion && param.control.fixed_dt > 0 &&
        (param.control.has_thermal_pressurization || var.pending_shear_heat || param.heat_point_sources.enabled ||
         param.bc.has_nondefault_temperature_boundary);
    const bool tensor_conduction = param.control.has_thermal_diffusion &&
        !param.mat.conductivity_shapes.empty() && var.mat->has_conductivity_shape;
    // With buoyancy off, the pressure and geometry fix the transport operator
    // for this entire thermal update.
    std::unique_ptr<ThermalOperator[]> operators;
    if (advect_heat && !hydraulic_buoyancy(param))
        operators.reset(new ThermalOperator[mpi_element_end(var)]);
    double fine_height = var.local_step.heat_height_cutoff;
    if (advect_heat || check_fixed_conduction || tensor_conduction || fine_height > 0) {
        // A short inflow pulse can be faster than its whole-step mean.
        if (var.injected_volume_rate) assemble_inflow(param, var, -var.dt, 0, true);
        if (advect_heat)
            var.thermal_step_limit = temperature_step_limit<true>(param, var, work, operators.get());
        else if (var.thermal_step_limit == 0)
            var.thermal_step_limit = temperature_step_limit<false>(param, var, work, nullptr);
        // Ordinary conduction uses the Euler stability bound. Fixed coupled
        // conduction uses half that bound to avoid reversing an eigenmode.
        const double dt_to_check = check_fixed_conduction ? var.dt : 0.5*var.dt;
        if (advect_heat || dt_to_check > var.thermal_step_limit)
            steps = explicit_substeps(var.dt, var.thermal_step_limit,
                                      "Thermal timestep needs too many explicit substeps.");
    }
    // A distorted simplex can have a stricter assembled row bound
    // than the altitude estimate. In that case refresh every flux.
    if (steps > 1) fine_height = 0.;
    else if (fine_height > 0) steps = 2;
    const double dt = var.dt / steps;
    for (int i = 0; i < steps; ++i) {
        // Each substep reads its neighbours' ghost temperatures; the dispatcher exchanges the last.
        if (i > 0) mpi_sync(var, temperature, MpiEntity::Node);
        if (advect_heat)
            temperature_step<true>(param, var, temperature, work, dt, -(steps-i-1)*dt, operators.get());
        else
            temperature_step<false>(param, var, temperature, work, dt, -(steps-i-1)*dt, nullptr,
                                    i == 0 ? 0. : fine_height);
    }
    if (operators || var.pending_shear_heat) {
        #pragma acc wait
    }
    if (var.pending_shear_heat) std::fill(var.pending_shear_heat->begin(), var.pending_shear_heat->end(), 0.0);
}

void ShearHeatReport::warn(int step)
{
    if (count == 0) return;
    std::fprintf(stderr, "Warning: through step %d, %zu element updates had negative plastic work "
                 "(minimum %.17g J/m^3, omitted energy %.17g %s).\n",
                 step, count, minimum, omitted_energy, NDIMS == 2 ? "J/m" : "J");
    *this = {};
    reported = true;
}

void accumulate_shear_heat(const Variables &var, ShearHeatReport &report)
{
    MARK_CALL(var);
    if (!var.pending_shear_heat) return;
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::ShearHeat, var)) {
        const auto step = var.mpi->shear_heat_report();
        report.count += step.count;
        report.minimum = std::min(report.minimum, step.minimum);
        report.omitted_energy += step.omitted_energy;
        return;
    }
#endif
    const int owned = mpi_element_end(var);
    #pragma acc wait
    int invalid = 0;
    int negative = 0;
    double minimum = 0, omitted_energy = 0;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(owned) reduction(|:invalid) reduction(+:negative,omitted_energy) reduction(min:minimum) if(sums_in_parallel())
#endif
    #pragma acc parallel loop if(sums_in_parallel() && des_acc_offload_enabled()) gang vector firstprivate(owned) reduction(|:invalid) reduction(+:negative,omitted_energy) reduction(min:minimum)
    for (int e = 0; e < owned; ++e) {
        const double power = (*var.shear_heating_rate)[e];
        const double density = power * var.dt;
        const double energy = density * (*var.volume)[e];
        if (power < 0) {
            ++negative;
            minimum = std::min(minimum, density);
            omitted_energy -= energy;
            (*var.shear_heating_rate)[e] = 0;
        }
        if (energy > 0) (*var.pending_shear_heat)[e] += energy;
        if (!(std::isfinite(energy) && std::isfinite((*var.pending_shear_heat)[e]))) invalid = 1;
    }
    if (invalid) die(EXIT_RUNTIME_NAN, "Non-finite accepted shear work or pending heat.");
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) {
        negative = var.mpi->sum(negative);
        if (negative) {
            var.mpi->minimum(&minimum, 1);
            omitted_energy = var.mpi->sum(omitted_energy);
        }
    }
#endif
    report.count += negative;
    report.minimum = std::min(report.minimum, minimum);
    report.omitted_energy += omitted_energy;
}

void update_strain_rate(const Variables& var, tensor_t& strain_rate)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::StrainRate, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, strain_rate) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee; ++e) {
#ifdef THREED
        double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
        double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
        get_local_shape_fn(var, e, shpdx, shpdz);
#endif
        TensorAccessor s = strain_rate[e];
        
        ConstArrayIndirectAccessor v = var.vel->view_const((*var.connectivity)[e]);

        // XX component
        int n = 0;
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += v[i][0] * shpdx[i];

#ifdef THREED
        // YY component
        n = 1;
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += v[i][1] * shpdy[i];
#endif

        // ZZ component
#ifdef THREED
        n = 2;
#else
        n = 1;
#endif
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += v[i][NDIMS-1] * shpdz[i];

#ifdef THREED
        // XY component
        n = 3;
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += 0.5 * (v[i][0] * shpdy[i] + v[i][1] * shpdx[i]);
#endif

        // XZ component
#ifdef THREED
        n = 4;
#else
        n = 2;
#endif
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += 0.5 * (v[i][0] * shpdz[i] + v[i][NDIMS-1] * shpdx[i]);

#ifdef THREED
        // YZ component
        n = 5;
        s[n] = 0;
        for (int i=0; i<NODES_PER_ELEM; ++i)
            s[n] += 0.5 * (v[i][1] * shpdz[i] + v[i][2] * shpdy[i]);
#endif
    }
}


void update_viscosity(const Variables& var, double_vec& viscosity)
{
    MARK_CALL(var);
    // A host loop: it runs only at the start of a run and for output after a remesh.
    #pragma acc wait
    #pragma omp parallel for default(none) shared(var, viscosity)
    for (int e=0; e<var.nelem; ++e)
        viscosity[e] = var.mat->visc(e);
}


void apply_damping(const Param& param, const Variables& var, array_t& force)
{
    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // flatten 2d arrays to simplify indexing
    const double small_vel = 1e-13;

    switch (param.control.damping_option) {
    case 0:
        // no damping, stress field can become very noisy
        break;
    case 1:
        // damping when force and velocity are parallel
        // acclerating when force and velocity are anti-parallel
#ifndef ACC
#ifdef GPP1X
        #pragma omp parallel for default(none) \
            shared(var, param, force, small_vel)
#else
        #pragma omp parallel for default(none) \
            shared(var, param, force)  firstprivate(small_vel)
#endif
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async
        for (int i=0; i<var.nnode; ++i) {
            for (int j=0;j<NDIMS;j++)
                if (std::fabs((*var.vel)[i][j]) > small_vel) {
                    force[i][j] -= param.control.damping_factor * std::copysign(force[i][j], (*var.vel)[i][j]);
                }
        }
        break;
    case 2:
        // damping prop. to force
#ifndef ACC
        #pragma omp parallel for default(none) \
            shared(var, param, force)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async
        for (int i=0; i<var.nnode; ++i) {
            for (int j=0;j<NDIMS;j++)
                force[i][j] -= param.control.damping_factor * force[i][j];
        }
        break;
    case 3:
        // damping when force and velocity are parallel
        // weakly acclerating when force and velocity are anti-parallel
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, param, force)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async
        for (int i=0; i<var.nnode; ++i) {
            for (int j=0;j<NDIMS;j++) {
                if ((force[i][j]<0) == ((*var.vel)[i][j]<0)) {
                    // strong damping
                    force[i][j] -= param.control.damping_factor * force[i][j];
                }
                else {
                    // weak acceleration
                    force[i][j] += (1 - param.control.damping_factor) * force[i][j];
                }
            }
        }
        break;
    case 4:
        // rayleigh damping
#ifndef ACC
#ifdef GPP1X
        #pragma omp parallel for default(none) \
            shared(var, param, force, small_vel)
#else
        #pragma omp parallel for default(none) \
            shared(var, param, force)  firstprivate(small_vel)
#endif
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i=0; i<var.nnode; ++i) {
            double mass = (*var.mass)[i];
            double young = (*var.ymass)[i];
            double critical_coeff = 2.0 * std::sqrt(mass * young);
            for (int j=0;j<NDIMS;j++)
                if (std::fabs((*var.vel)[i][j]) > small_vel) {
                    double f_C = param.control.damping_factor * std::copysign(force[i][j], (*var.vel)[i][j]);
                    double f_V = critical_coeff * (*var.vel)[i][j];
                    double f_damping = (std::fabs(f_C) < std::fabs(f_V)) ? f_V : f_C;
                    force[i][j] -= f_damping;
                }
        }
        break;
    default:
        if (mpi_reports(var))
            std::cerr << "Error: unknown damping_option: " << param.control.damping_option << '\n';
        die_together(EXIT_CONFIG_VALUE);
    }
}

// Mass-proportional damping of the fluctuating part of the velocity:
// f -= m (v - vbar) (1 - exp(-alpha dt)) / dt, the exact decay of the fluctuation over one step.
// Only reads var: vbar is advanced once per step by update_highpass_mean, so extra force
// evaluations (e.g. for output during remeshing) do not change the physics.
static void apply_highpass_damping(const Variables& var, array_t& force)
{
    if (!var.vel_highpass_mean) return;
    const double dt = var.dt;
    const double cf = -portable::expm1(-var.highpass_rate * dt) / dt;
    const array_t& vm = *var.vel_highpass_mean;
    if ((int)vm.size() != var.nnode)
        die(EXIT_INTERNAL_ASSERT, "vel_highpass_mean is not sized to the mesh; remeshing must interpolate it.");
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, force, vm) firstprivate(cf)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(cf)
    for (int i=0; i<var.nnode; ++i) {
        const double m = (*var.mass)[i];
        for (int j=0; j<NDIMS; j++)
            force[i][j] -= cf * m * ((*var.vel)[i][j] - vm[i][j]);
    }
}


// Relax vbar toward v over control.highpass_averaging_time. Called once per time step,
// after update_velocity.
void update_highpass_mean(Variables& var)
{
    MARK_CALL(var);
    if (!var.vel_highpass_mean) return;
    const double w = -portable::expm1(-var.dt / var.highpass_averaging_time);
    array_t& vm = *var.vel_highpass_mean;
#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vm) firstprivate(w)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async firstprivate(w)
    for (int i=0; i<var.nnode; ++i)
        for (int j=0; j<NDIMS; j++)
            vm[i][j] += w * ((*var.vel)[i][j] - vm[i][j]);
}


void init_highpass_damping(const Param& param, Variables& var)
{
    if (!var.vel_highpass_mean) return;
    double L = 0, H = std::numeric_limits<double>::max(), c = 0;
    if (!var.vel_highpass_mean_from_chkpt) {
        // derived values are fixed at the start of a run (a restart reads them back), so they
        // do not drift with the domain
        for (int d=0; d<NDIMS; d++) {
            double lo = (*var.coord)[0][d], hi = lo;
            for (int i=1; i<var.nnode; ++i) {
                lo = std::min(lo, (*var.coord)[i][d]);
                hi = std::max(hi, (*var.coord)[i][d]);
            }
            L = std::max(L, hi - lo);
            H = std::min(H, hi - lo);
        }
        c = var.max_vbc_val * param.control.inertial_scaling;  // find_max_vbc keeps it > 0
        var.highpass_rate = param.control.highpass_damping_rate > 0 ? param.control.highpass_damping_rate : 50 * c / L;
        var.highpass_averaging_time = param.control.highpass_averaging_time;  // required > 0
        for (int i=0; i<var.nnode; ++i)
            for (int j=0; j<NDIMS; j++)
                (*var.vel_highpass_mean)[i][j] = (*var.vel)[i][j];
        std::printf("  High-pass damping: alpha = %.3g 1/s, T_f = %.3g s (c = %.3g m/s, L = %.3g m, H = %.3g m,\n"
                    "  10 H / c = %.3g s). Motion slower than T_f, gravity-driven adjustment included,\n"
                    "  is slowed by sqrt(1 + alpha T_f) = %.3g.\n",
                    var.highpass_rate, var.highpass_averaging_time, c, L, H, 10 * H / c,
                    std::sqrt(1 + var.highpass_rate * var.highpass_averaging_time));
    }
    else
        std::printf("  High-pass damping: alpha = %.3g 1/s, T_f = %.3g s (from the checkpoint)\n",
                    var.highpass_rate, var.highpass_averaging_time);
    std::fflush(stdout);
}

/*
#pragma acc routine seq
static double rho(const conn_t &var_connectivity, \
    const double_vec &var_temperature, const int_vec2D &var_elemmarkers, \
    const double_vec &rho0, const double_vec &alpha, int nmat,  int e)
{
    const double celsius0 = 273;

    // average temperature of this element
    double T = 0;
    const int *conn = var_connectivity[e];
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        T += var_temperature[conn[i]];
    }
    T /= NODES_PER_ELEM;

    double TinCelsius = T - celsius0;
    double result = 0;
    int n = 0;
    for (int m=0; m<nmat; m++) {
        // TODO: compressibility
        result += rho0[m] * (1 - alpha[m] * TinCelsius) * var_elemmarkers[e][m];
        n += var_elemmarkers[e][m];
    }
    return result / n;
}
*/

void update_force(const Param& param, const Variables& var, array_t& force, array_t& force_residual,
                  elem_cache& tmp_result, array_t* force_undamped, double displacement_dt, bool damp_force,
                  array_t* node_force_magnitude)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Force, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);
    const bool partial = param.control.has_hydraulic_diffusion && var.mat->has_partial_saturation && !var.fixed_stress_buffer;

    const bool balance = !param.control.hydrostatic_density.empty();
    PROFILE_RANGE(__FUNCTION__);

#ifndef ACC
    #pragma omp parallel default(none) shared(var,param,force,tmp_result,node_force_magnitude) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,partial,balance)
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne,partial,balance)
        for (int e=mpi_eb; e<mpi_ee;e++) {
#ifdef THREED
            double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdy, shpdz);
#else
            double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdz);
#endif
            TensorAccessor s = (*var.stress)[e];
            double vol = (*var.volume)[e];
            ElemCacheAccessor tr = tmp_result[e];

            double reference = 0., buoy = 0.;
            if (param.control.gravity != 0) {
                double density = element_bulk_density(param, var, e, partial);
                if (balance) {
                    const auto nodes = (*var.connectivity)[e];
                    double z = 0.;
                    for (int i=0; i<NODES_PER_ELEM; ++i) z += (*var.coord)[nodes[i]][NDIMS-1];
                    z /= NODES_PER_ELEM;
                    density -= hydrostatic_density(param,z);
                    reference = ref_pressure(param,z);
                }
                buoy = density * param.control.gravity / NODES_PER_ELEM;
            }


            for (int i=0; i<NODES_PER_ELEM; ++i) {
#ifdef THREED
                tr[i] = ((s[0]+reference)*shpdx[i] + s[3]*shpdy[i] + s[4]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM] = (s[3]*shpdx[i] + (s[1]+reference)*shpdy[i] + s[5]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM*2] = (s[4]*shpdx[i] + s[5]*shpdy[i] + (s[2]+reference)*shpdz[i] + buoy) * vol;
#else
                tr[i] = ((s[0]+reference)*shpdx[i] + s[2]*shpdz[i]) * vol;
                tr[i+NODES_PER_ELEM] = (s[2]*shpdx[i] + (s[1]+reference)*shpdz[i] + buoy) * vol;
#endif
            }
        }

#if !defined(ACC) && defined(USEMPI)
        #pragma omp master
#endif
        {
            mpi_begin_gather(var,tmp_result,NODES_PER_ELEM*NDIMS);
        }
#if !defined(ACC) && defined(USEMPI)
        #pragma omp barrier
#endif
        const int passes=mpi_gather_passes(var);
        for(int pass=0;pass<passes;++pass) {
            if(pass==1) {
#if !defined(ACC) && defined(USEMPI)
                #pragma omp master
#endif
                mpi_finish_gather(var);
#if !defined(ACC) && defined(USEMPI)
                #pragma omp barrier
#endif
            }
            const MpiNodeRows rows=mpi_gather_nodes(var,pass);
#ifndef ACC
            #pragma omp for
#endif
            #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(rows)
            for(int row=0;row<rows.count;++row) {
                const int n=rows.ids?rows.ids[row]:row;
                double magnitude[NDIMS] = {};
                ArrayAccessor f = force[n];
                f = 0;
                const int npatch = var.support.size(n);
                const int* patch = var.support.patch(n);
                const int* lpatch = var.support.local(n);
                for (int k=0;k<npatch;++k) {
                    ConstElemCacheAccessor tr = tmp_result[patch[k]];
                    const int i = lpatch[k];
                    for (int j=0;j<NDIMS;j++)
                    {
                        if (node_force_magnitude) magnitude[j] += std::abs(tr[i+NODES_PER_ELEM*j]);
                        f[j] -= tr[i+NODES_PER_ELEM*j];
                    }
                }
                if (node_force_magnitude)
                    for (int d=0; d<NDIMS; ++d) (*node_force_magnitude)[n][d] = magnitude[d];
            }
        }
    }

    apply_stress_bcs(param, var, force, displacement_dt);

    if (!param.ic.has_body_force_adjustment) apply_stress_bcs_neumann(param, var, force);
    apply_platen_force(param, var, force);
    // The residual is the undamped force, as the PT solver also reports it.
#ifndef ACC
    #pragma omp parallel for default(none) shared(force, force_residual) firstprivate(mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async firstprivate(mpi_ne)
    for (int n=0; n<mpi_ne; ++n)
        for (int d=0; d<NDIMS; ++d)
            force_residual[n][d] = force[n][d];
    if (force_undamped) {
        // Same accelerator queue as assembly and damping; the wait below makes
        // both outputs visible to the caller. Constraint projection is separate.
#ifndef ACC
        #pragma omp parallel for default(none) shared(var, force, force_undamped) firstprivate(mpi_ne)
#endif
        #pragma acc parallel loop gang vector async firstprivate(mpi_ne)
        for (int n=0; n<mpi_ne; ++n)
            for (int d=0; d<NDIMS; ++d)
                (*force_undamped)[n][d] = force[n][d];
    }
    if (damp_force) {
        remove_slant_wall_normal_force(param, var, force);
        apply_damping(param, var, force);
        apply_highpass_damping(var, force);
        apply_platen_force(param, var, force);
    }

    #pragma acc wait

}

double calculate_residual_force(const Variables& var, array_t& force_residual)
{
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Residual, var, 0.0)) return var.mpi->result();
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);
    double l2 = 0.0;
    double num = var.nnode * NDIMS;
#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) num = var.mpi->global_nodes() * NDIMS;
#endif

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, force_residual, num) reduction(+:l2) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) copy(l2) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int i=mpi_nb; i<mpi_ne; ++i)
        for (int j = 0; j < NDIMS; ++j) {
            const double contribution = std::pow(force_residual[i][j], 2) / num;
#ifdef ACC
            #pragma acc atomic update
#endif
            l2 += contribution;
        }

    #pragma acc wait

#ifdef USEMPI
    if (var.mpi && var.mpi->in_kernel()) l2 = var.mpi->sum(l2);
#endif
    return std::sqrt(l2);
}



// Project the force onto free fine-node components. Intermediate stages
// reuse the displacement storage and leave the physical force unchanged.
static void compute_local_wave_displacement(const Param &param, Variables &var, array_t &u, int stage)
{
    auto &plan = var.local_step;
    const int nodes = mpi_node_end(var);
    const double cutoff = plan.wave_height_cutoff;
    const double *height = plan.element_height.data();
    const bool first = stage == plan.wave_substeps-1;
    const bool classify = !plan.partition_ready;
    const bool platen = param.bc.vbc_z1 == 8;
    int *is_fine_wave_node = plan.is_fine_wave_node.data();
    const double scale = var.dt*var.dt*plan.wave_stage_weights[stage-1];
#ifndef ACC
    #pragma omp parallel for default(none) shared(var,u) firstprivate(nodes,height,cutoff,scale,first,is_fine_wave_node,classify,platen)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async deviceptr(height,is_fine_wave_node)
    for (int n=0; n<nodes; ++n) {
        bool fine = false;
        if (classify) {
            const int *patch = var.support.patch(n);
            for (int i=0; i<var.support.size(n); ++i)
                fine |= height[patch[i]] < cutoff;
            // A platen's vertical motion is a single degree of freedom.
            fine |= platen && ((*var.bcflag)[n] & BOUNDZ1);
            is_fine_wave_node[n] = fine;
        } else {
            fine = is_fine_wave_node[n];
        }
        if (!fine) {
            u[n] = 0.;
            continue;
        }
        const double weight = scale/(*var.mass)[n];
        for (int d=0; d<NDIMS; ++d)
            u[n][d] = weight*(first ? (*var.force)[n][d] : u[n][d]);
    }
    plan.partition_ready = true;
    apply_vbcs(param,var,u,true,true);
    if (platen) apply_platen_velocity(param,var,u);
    mpi_sync(var,u,MpiEntity::Node);
}

// The slot following the tensor marks nonzero support until traction assembly.
static constexpr int wave_active = NSTR;
static constexpr int wave_mean_stress = NSTR+1;

// Store the symmetric gradient and its volume-weighted trace for
// the same anti-locking projection used by update_stress().
static void compute_local_wave_strain(Variables &var, const array_t &u, bool distributed)
{
    const int count = mpi_element_end(var);
    const int *is_fine_wave_node = distributed ? nullptr : var.local_step.is_fine_wave_node.data();
#ifndef ACC
    #pragma omp parallel for default(none) shared(var,u) firstprivate(count,is_fine_wave_node)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async deviceptr(is_fine_wave_node)
    for (int e=0; e<count; ++e) {
        const auto conn = (*var.connectivity)[e];
        auto strain = (*var.tmp_result)[e];
        bool active = false;
        if (is_fine_wave_node) {
            for (int i=0; i<NODES_PER_ELEM; ++i) active |= is_fine_wave_node[conn[i]] != 0;
        } else {
            // Halo displacements have already been exchanged.
            for (int i=0; i<NODES_PER_ELEM; ++i)
                for (int d=0; d<NDIMS; ++d) active |= u[conn[i]][d] != 0.;
        }
        strain[wave_active] = active;
        if (!active) {
            (*var.etmp)[e] = 0.;
            continue;
        }
        double g[NDIMS][NODES_PER_ELEM], gradient[NDIMS][NDIMS] = {};
        get_shape_gradients(var,e,g);
        for (int i=0; i<NODES_PER_ELEM; ++i)
            for (int d=0; d<NDIMS; ++d)
                for (int j=0; j<NDIMS; ++j)
                    gradient[d][j] += u[conn[i]][d]*g[j][i];
        int k = NDIMS;
        double trace = 0.;
        for (int d=0; d<NDIMS; ++d) {
            trace += gradient[d][d];
            strain[d] = gradient[d][d];
            for (int j=d+1; j<NDIMS; ++j)
                strain[k++] = .5*(gradient[d][j]+gradient[j][d]);
        }
        (*var.etmp)[e] = trace*(*var.volume)[e];
    }
}

// Linear storage uses the element mean Bishop coefficient in the
// strain source. Finite density weights the individual corners below.
#pragma acc routine seq
static double wave_volume_change(const Param &param, const Variables &var, int e, double dilation)
{
    if (dilation == 0.) return 0.;
    if (var.fixed_stress_buffer)
        return effective_fluid_volume(param,var,e)*dilation/NODES_PER_ELEM;
    double coupling = var.mat->alpha_biot(e);
    if (var.mat->active_retention && coupling != 0.) {
        double chi = 0.;
        const auto conn = (*var.connectivity)[e];
        for (int i=0; i<NODES_PER_ELEM; ++i)
            chi += element_effective_saturation(*var.mat,e,(*var.ppressure)[conn[i]]);
        coupling *= chi/NODES_PER_ELEM;
    }
    return (*var.volume)[e]*coupling*dilation/NODES_PER_ELEM;
}

static void compute_local_wave_stress(const Param &param, Variables &var, bool undrained)
{
    const int count = mpi_element_end(var);
    const bool maxwell = param.mat.rheol_type == MatProps::rh_maxwell;
    const bool viscous = param.mat.rheol_type == MatProps::rh_viscous;
    const bool plane = param.mat.is_plane_strain;
    const bool mixed = param.control.is_using_mixed_stress;
#ifndef ACC
    const bool directional = !param.mat.ti_stiffness.empty() || !param.mat.ti_viscosity_ratios.empty();
    #pragma omp parallel for default(none) shared(var,param) firstprivate(count,maxwell,viscous,plane,mixed,undrained,directional)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e=0; e<count; ++e) {
        auto s = (*var.tmp_result)[e];
        const double dilation = element_mean((*var.connectivity)[e],*var.ntmp);
        if (!s[wave_active]) {
            if (dilation == 0.) {
                if (undrained) s[wave_mean_stress] = 0.;
                continue;
            }
            for (int j=0; j<NSTR; ++j) s[j] = 0.;
            s[wave_active] = 1.;
        }
#ifndef ACC
        if (directional) {
            ti_wave_stress(var,e,s,dilation);
            s[wave_mean_stress] = 0.;
            (*var.etmp)[e] = undrained ? wave_volume_change(param,var,e,dilation) : 0.;
            continue;
        }
#endif
        // Plastic return and frictional work belong to the physical step.
        // Only recoverable strain drives the wave, including the bulk
        // constraint of a purely viscous material.
        double bulk, shear;
        var.mat->elastic_moduli(e,bulk,shear);
        if (viscous) shear = 0.;
        if (maxwell) shear /= 1+.5*var.dt*shear/(*var.viscosity)[e];
        double trace = 0.;
        for (int d=0; d<NDIMS; ++d) trace += s[d];
        // In plane strain the out-of-plane stress participates in
        // the mixed pressure. Only the in-plane traction is needed.
        const double mean = dilation/(plane || !maxwell ? 3 : NDIMS);
        const double normal = (dilation-trace)/NDIMS - mean;
        for (int d=0; d<NDIMS; ++d) s[d] += normal;
        for (int j=0; j<NSTR; ++j) s[j] *= 2*shear;
        double pressure = bulk*dilation;
        if (!plane) {
            const double offset = 2*shear*(dilation/NDIMS-mean);
            pressure += offset;
            for (int d=0; d<NDIMS; ++d) s[d] -= offset;
        }
        if (undrained) {
            s[wave_mean_stress] = pressure;
            (*var.etmp)[e] = wave_volume_change(param,var,e,dilation);
        } else
            (*var.etmp)[e] = mixed ? pressure*(*var.volume)[e] : pressure;
    }
}

// The two pressure potentials have different derivatives. Linear
// storage uses Se p. Finite-density storage uses the integral of S.
#pragma acc routine seq
static double wave_coupling(const Variables &var, int e, int i, int n)
{
    double alpha = var.mat->host_coupling(e);
    if (var.mat->active_retention && alpha != 0.) {
        const double p = (*var.ppressure)[n];
        if (!var.fixed_stress_buffer) {
            double slope;
            const double chi = element_effective_saturation(*var.mat,e,p,nullptr,nullptr,nullptr,&slope);
            return alpha*(chi+p*slope);
        }
        double saturation;
        element_effective_saturation(*var.mat,e,p,&saturation);
        alpha *= saturation;
    }
    // A vented opening takes up volume at constant pressure until filled.
    if (var.new_porosity_at_vertex && (*var.water_saturation_in_new_pores)[n] == 1.) {
        const double pore = (*var.new_porosity_at_vertex)[e*NODES_PER_ELEM+i];
        if (pore > 0.) alpha += var.mat->opened_biot(e,pore);
    }
    return alpha;
}

// Apply the frozen fluid tangent without changing mass or pressure.
// For a free node the pressure drop is the mass change at fixed
// pressure divided by the same positive slope as in the mass inverse.
static void project_wave_pressure(Variables &var)
{
    mpi_sync(var,*var.etmp,MpiEntity::Element);
    const int nodes = mpi_node_end(var);
    const bool finite_density = var.fixed_stress_buffer;
    const double *storage = finite_density ? var.nodal_pressure_storage->data() :
                                            var.local_step.linear_pressure_storage.data();
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(nodes,storage,finite_density)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) async deviceptr(storage)
    for (int n=0; n<nodes; ++n) {
        const double slope = storage[n];
        double content = 0.;
        if (slope > 0.) {
            double density = finite_density ? 0. : 1.;
            const int *patch = var.support.patch(n), *local = var.support.local(n);
            for (int i=0; i<var.support.size(n); ++i) {
                const int e = patch[i];
                const double volume = (*var.etmp)[e];
                if (volume == 0.) continue;
                const double coupling = finite_density ? wave_coupling(var,e,local[i],n) : 1.;
                if (coupling == 0.) continue;
                if (density == 0.)
                    density = fluid_density(*var.mat,(*var.ppressure)[n],(*var.temperature)[n],
                                            var.fluid_reference_temperature);
                content += volume*coupling*density;
            }
        }
        (*var.ntmp)[n] = slope > 0. ? content/slope : 0.;
    }
    mpi_sync(var,*var.ntmp,MpiEntity::Node);
}

#pragma acc routine seq
static double wave_pressure_load(const Variables &var, int e)
{
    const auto conn = (*var.connectivity)[e];
    if (!var.mat->active_retention && !var.new_porosity_at_vertex)
        return var.mat->host_coupling(e)*element_mean(conn,*var.ntmp);
    double load = 0.;
    for (int i=0; i<NODES_PER_ELEM; ++i) {
        const int n = conn[i];
        const double drop = (*var.ntmp)[n];
        if (drop != 0.) load += wave_coupling(var,e,i,n)*drop;
    }
    return load/NODES_PER_ELEM;
}

// Smooth the total mean stress, including the pressure correction, just
// as NMD_stress does on the accepted state. The pressure halo is current.
static void project_mixed_wave_stress(Variables &var)
{
    const int count = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(count)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) async
    for (int e=0; e<count; ++e) {
        const double mean = (*var.tmp_result)[e][wave_mean_stress]+wave_pressure_load(var,e);
        (*var.etmp)[e] = mean*(*var.volume)[e];
    }
    project_wave_field_to_nodes(var,*var.etmp);
}

static void assemble_wave_tractions(Variables &var, bool mixed, bool distributed, bool undrained)
{
    const int count = mpi_element_end(var);
#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(count,mixed,distributed,undrained)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
    for (int e=0; e<count; ++e) {
        auto row = (*var.tmp_result)[e];
        const double pressure = mixed ? element_mean((*var.connectivity)[e],*var.ntmp) :
            undrained ? row[wave_mean_stress]+wave_pressure_load(var,e) : (*var.etmp)[e];
        const bool active = pressure != 0. || row[wave_active];
        // Reuse the pressure slot as a local activity mask. Distributed
        // meshes exchange zero tractions instead of a second halo mask.
        if (!distributed) (*var.etmp)[e] = active;
        if (!active) {
            if (distributed) row = 0.;
            continue;
        }
        if (!row[wave_active])
            for (int j=0; j<NSTR; ++j) row[j] = 0.;
        double g[NDIMS][NODES_PER_ELEM], stress[NDIMS][NDIMS];
        get_shape_gradients(var,e,g);
        int k = NDIMS;
        for (int d=0; d<NDIMS; ++d) {
            stress[d][d] = row[d]+pressure;
            for (int j=d+1; j<NDIMS; ++j) stress[d][j] = stress[j][d] = row[k++];
        }
        for (int d=0; d<NDIMS; ++d)
            for (int i=0; i<NODES_PER_ELEM; ++i) {
                double traction = 0.;
                for (int j=0; j<NDIMS; ++j) traction += stress[d][j]*g[j][i];
                row[d*NODES_PER_ELEM+i] = traction*(*var.volume)[e];
            }
    }
    mpi_sync(var,*var.tmp_result,MpiEntity::Element,NDIMS*NODES_PER_ELEM);
}

static void gather_wave_force(Variables &var, array_t &u, bool last, bool distributed)
{
    const int nodes = mpi_node_end(var);
    const int *is_fine_wave_node = last ? nullptr : var.local_step.is_fine_wave_node.data();
#ifndef ACC
    #pragma omp parallel for default(none) shared(var,u) firstprivate(nodes,last,distributed,is_fine_wave_node)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async deviceptr(is_fine_wave_node)
    for (int n=0; n<nodes; ++n) {
        if (!last && !is_fine_wave_node[n]) continue;
        const int *patch = var.support.patch(n), *local = var.support.local(n);
        double correction[NDIMS] = {};
        for (int k=0; k<var.support.size(n); ++k) {
            if (!distributed && !(*var.etmp)[patch[k]]) continue;
            const auto row = (*var.tmp_result)[patch[k]];
            for (int d=0; d<NDIMS; ++d)
                correction[d] += row[d*NODES_PER_ELEM+local[k]];
        }
        for (int d=0; d<NDIMS; ++d) {
            const double force = (*var.force)[n][d]-correction[d];
            if (last) (*var.force)[n][d] = force;
            else u[n][d] = force;
        }
    }
}

void integrate_local_waves(const Param &param, Variables &var, array_t &displacement)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::LocalWaves,var)) return;
#endif
    bool distributed = false;
#ifdef USEMPI
    distributed = var.mpi && var.mpi->in_kernel();
#endif
    displacement.resize(var.nnode,false);
    const int steps = var.local_step.wave_substeps;
    const bool undrained = var.local_step.needs_pressure_tangent();
    var.local_step.is_fine_wave_node.resize(mpi_node_end(var));
    for (int stage=steps-1; stage>0; --stage) {
        compute_local_wave_displacement(param,var,displacement,stage);
        compute_local_wave_strain(var,displacement,distributed);
        project_wave_field_to_nodes(var,*var.etmp);
        compute_local_wave_stress(param,var,undrained);
        if (undrained) project_wave_pressure(var);
        if (param.control.is_using_mixed_stress) {
            if (undrained) project_mixed_wave_stress(var);
            else project_wave_field_to_nodes(var,*var.etmp);
        }
        assemble_wave_tractions(var,param.control.is_using_mixed_stress,distributed,undrained);
        gather_wave_force(var,displacement,stage == 1,distributed);
    }
    if (param.bc.vbc_z1 == 8) apply_platen_force(param,var,*var.force);
}

void update_velocity(const Param& param, const Variables& var, array_t& vel, double fraction)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Velocity, var, fraction)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);
    const double dt = fraction*var.dt;

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, vel) firstprivate(dt,mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async firstprivate(dt,mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int i=mpi_nb; i<mpi_ne; ++i)
        for (int j=0;j<NDIMS;j++)
            vel[i][j] += dt * (*var.force)[i][j] / (*var.mass)[i];

    apply_platen_velocity(param, var, vel);
    // A half kick feeds the drift or completes the step before the next MPI exchange.
    if (fraction != 1.) apply_vbcs(param, var, vel);
}

void update_coordinate(const Variables& var, array_t& coord)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Coordinate, var, 0.0)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE_DETAIL(__FUNCTION__);
    // double* x = var.coord->data();
    // const double* v = var.vel->data();

    // for gpu parallelization dt and bound need to be sent to 

#ifndef ACC
    #pragma omp parallel for default(none) shared(var) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector collapse(2) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int i=mpi_nb; i<mpi_ne; ++i) {
        for (int j=0 ; j<NDIMS; ++j){
            (*var.coord)[i][j] += (*var.vel)[i][j] * var.dt;
        }
        
    }
}


namespace {

#ifdef THREED
    #pragma acc routine seq
    void jaumann_rate_3d(TensorAccessor s, double dt, double w3, double w4, double w5)
    {
        double s_inc[NSTR];

        s_inc[0] =-2.0 * s[3] * w3 - 2.0 * s[4] * w4;
        s_inc[1] = 2.0 * s[3] * w3 - 2.0 * s[5] * w5;
        s_inc[2] = 2.0 * s[4] * w4 + 2.0 * s[5] * w5;
        s_inc[3] = s[0] * w3 - s[1] * w3 - s[4] * w5 - s[5] * w4;
        s_inc[4] = s[0] * w4 - s[2] * w4 + s[3] * w5 - s[5] * w3;
        s_inc[5] = s[1] * w5 - s[2] * w5 + s[3] * w4 + s[4] * w3;

        for(int i=0; i<NSTR; ++i)  {
            s[i] += dt * s_inc[i];
        }
    }

#else
    #pragma acc routine seq
    void jaumann_rate_2d(TensorAccessor s, double dt, double w2)
    {
        double s_inc[NSTR];

        s_inc[0] =-2.0 * s[2] * w2;
        s_inc[1] = 2.0 * s[2] * w2;
        s_inc[2] = s[0] * w2 - s[1] * w2;

        for(int i=0; i<NSTR; ++i)  {
            s[i] += dt * s_inc[i];
        }
    }

#endif

}


void rotate_stress(const Variables &var, tensor_t &stress, tensor_t &strain,
                   double dt)
{
    MARK_CALL(var);
#ifdef USEMPI
    if (var.mpi && var.mpi->dispatch(MpiOp::Rotation, var, dt)) return;
#endif
    const int mpi_eb = 0, mpi_ee = mpi_element_end(var);
    const int mpi_nb = 0, mpi_ne = mpi_node_end(var);

    PROFILE_RANGE(__FUNCTION__);
    // The tensor W and the Cauchy stress tensor, S, are
    //     [  0  w3  w4]     [s0 s3 s4]
    // W = [-w3   0  w5],  S=[s3 s1 s5],
    //     [-w4 -w5   0]     [s4 s5 s2]
    // with W_ij = (dv_j/dx_i - dv_i/dx_j) / 2, the transpose of the spin
    // tensor Omega_ij = (dv_i/dx_j - dv_j/dx_i) / 2. (2D: w2 = W_xz.)
    //
    // Stress (and strain) increment based on the Jaumann rate is
    // dt*(Omega*S-S*Omega) = dt*(S*W-W*S). S*W-W*S is also symmetric.
    // So, following the indexing of stress tensor,
    // we get
    // sj[0] = dt * ( -2 * s3 * w3 - 2 * s4 * w4)
    // sj[1] = dt * (  2 * s3 * w3 - 2 * s5 * w5)
    // sj[2] = dt * (  2 * s4 * w4 + 2 * s5 * w5)
    // sj[3] = dt * ( s0 * w3 - s1 * w3 - s4 * w5 - s5 * w4)
    // sj[4] = dt * ( s0 * w4 - s2 * w4 + s3 * w5 - s5 * w3)
    // sj[5] = dt * ( s1 * w5 - s2 * w5 + s3 * w4 + s4 * w3)

#ifndef ACC
    #pragma omp parallel for default(none) shared(var, stress, strain) \
        firstprivate(dt) firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
#endif
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector firstprivate(dt) async firstprivate(mpi_eb,mpi_ee,mpi_nb,mpi_ne)
    for (int e=mpi_eb; e<mpi_ee; ++e) {
        ConstConnAccessor conn = (*var.connectivity)[e];

#ifdef THREED

        double w3, w4, w5;
        {
            double shpdx[NODES_PER_ELEM], shpdy[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdy, shpdz);

            ConstArrayIndirectAccessor v = var.vel->view_const(conn);

            w3 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w3 += 0.5 * (v[i][1] * shpdx[i] - v[i][0] * shpdy[i]);

            w4 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w4 += 0.5 * (v[i][NDIMS-1] * shpdx[i] - v[i][0] * shpdz[i]);

            w5 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w5 += 0.5 * (v[i][NDIMS-1] * shpdy[i] - v[i][1] * shpdz[i]);
        }

        jaumann_rate_3d(stress[e], dt, w3, w4, w5);
        jaumann_rate_3d(strain[e], dt, w3, w4, w5);

#else

        double w2;
        {
            double shpdx[NODES_PER_ELEM], shpdz[NODES_PER_ELEM];
            get_local_shape_fn(var, e, shpdx, shpdz);

            ConstArrayIndirectAccessor v = var.vel->view_const(conn);

            w2 = 0;
            for (int i=0; i<NODES_PER_ELEM; ++i)
                w2 += 0.5 * (v[i][NDIMS-1] * shpdx[i] - v[i][0] * shpdz[i]);
        }

        jaumann_rate_2d(stress[e], dt, w2);
        jaumann_rate_2d(strain[e], dt, w2);

#endif
    }
}
