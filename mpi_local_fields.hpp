#ifndef DES_MPI_LOCAL_FIELDS_HPP
#define DES_MPI_LOCAL_FIELDS_HPP
#ifdef USEMPI
// Fields stored on compact compute meshes and reconstructed for output/management.
#define MPI_MMG_NODE_VECTORS(F) F(init_elem_size_n) F(refined_elem_size_n)
#define MPI_NODE_VECTORS(F) F(volume_n) F(mass) F(tmass) F(hmass) F(ymass) \
 F(temperature) F(pore_fill) F(ppressure) F(dppressure) F(fluid_source) F(fluid_point_source) \
 F(heat_source) F(injected_heat_rate) F(injected_volume_rate) \
 F(solid_mass) F(solid_capacity) F(fluid_split) F(pending_temperature) \
 MPI_MMG_NODE_VECTORS(F)
#define MPI_NODE_ARRAYS(F) F(coord) F(coord0) F(vel) F(force) F(force_residual)
#define MPI_ELEMENT_VECTORS(F) F(volume) F(volume_old) F(edvoldt) F(plstrain) \
 F(delta_plstrain) F(plstrain_remesh) F(stressyy) F(dpressure) F(viscosity) \
 F(old_mean_stress) F(radiogenic_source) F(dyn_fric_coeff) F(state_variable) F(porosity) \
 F(pending_shear_heat) F(shear_heating_rate) \
 F(pore_strain) F(pore_recovery) F(pore_dilation) F(pore_plastic_increment) \
 F(matrix_pressure) F(plastic_porosity) F(plastic_pore_content) F(pending_plastic_pore_content) \
 F(vol_drift) F(vol_ref)
// One contiguous row per simplex in local corner order.
#define MPI_ELEMENT_CORNERS(F) F(created_pores)
#define MPI_ELEMENT_ARRAYS(F) F(stress) F(strain) F(strain_rate) F(slip_eigenstrain) F(coord_e)
// Integer element fields: Fields packs doubles, so full() gathers these through a double copy.
#define MPI_ELEMENT_INT_VECTORS(F) F(deform_type)
// Copied at partitioning; kernels leave these tables unchanged, and root sends the rows
// again when its phase changes or surface deposition change them.
#define MPI_IMMUTABLE_ELEMENT_TABLES(F) F(material_fractions)
#endif
#endif
