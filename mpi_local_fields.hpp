#ifndef DES_MPI_LOCAL_FIELDS_HPP
#define DES_MPI_LOCAL_FIELDS_HPP
#ifdef USEMPI
// Fields stored on compact compute meshes and reconstructed for output/management.
#define MPI_MMG_NODE_VECTORS(F) F(init_elem_size_n) F(refined_elem_size_n)
#define MPI_NODE_VECTORS(F) F(volume_n) F(mass) F(tmass) F(nodal_pressure_storage) F(ymass) \
 F(temperature) F(water_saturation_in_new_pores) F(ppressure) F(pending_pressure_drop) F(fluid_source) F(fluid_point_source) \
 F(heat_source) F(injected_heat_rate) F(injected_volume_rate) \
 F(solid_mass) F(solid_capacity) F(fixed_stress_buffer) F(pending_temperature) \
 MPI_MMG_NODE_VECTORS(F)
#define MPI_NODE_ARRAYS(F) F(coord) F(coord0) F(vel) F(force) F(force_residual)
#define MPI_ELEMENT_VECTORS(F) F(volume) F(volume_old) F(edvoldt) F(plstrain) \
 F(delta_plstrain) F(plstrain_remesh) F(stressyy) F(dpressure) F(viscosity) \
 F(old_mean_stress) F(radiogenic_source) F(dyn_fric_coeff) F(state_variable) F(porosity) \
 F(pending_shear_heat) F(shear_heating_rate) \
 F(pore_strain) F(pore_closure_strain) F(recoverable_dilation) F(plastic_volume_strain_increment) \
 F(matrix_pressure) F(structural_porosity) F(plastic_pore_content) F(pending_plastic_pore_content)
// One contiguous row per simplex in local corner order.
#define MPI_ELEMENT_CORNERS(F) F(new_porosity_at_vertex)
#define MPI_ELEMENT_ARRAYS(F) F(stress) F(strain) F(strain_rate) F(slip_eigenstrain)
// Copied at partitioning; kernels leave these tables unchanged, and root sends the rows
// again when its phase changes or surface deposition change them.
#define MPI_IMMUTABLE_ELEMENT_TABLES(F) F(material_fractions)
#endif
#endif
