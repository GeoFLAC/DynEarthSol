#ifdef USEMPI
#include <mpi.h>
#include <algorithm>
#include <array>
#include <cctype>
#include <climits>
#include <cmath>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <map>
#include <new>
#include <numeric>
#include <set>
#include <sstream>
#include <utility>
#include "mpi_simulation.hpp"
#include "mpi_partition.hpp"
#include "field_table.hpp"
#include "mpi_transport.hpp"
#include "mpi_halo_kernels.hpp"
#ifdef ACC
#include <cuda_runtime.h>
#include <cstddef>
#include <openacc.h>
#endif
#include "bc.hpp"
#include "earthquake_state.hpp"
#include "fields.hpp"
#include "hydraulics.hpp"
#include "geometry.hpp"
#include "markerset.hpp"
#include "matprops.hpp"
#include "mesh.hpp"
#include "output.hpp"
#include "phasechanges.hpp"
#include "prescribed_slip.hpp"
#include "remeshing.hpp"
#include "rheology.hpp"
#include "runtime_info.hpp"
#include "pseudo_transient.hpp"
#ifdef HAS_GOSPL_CPP_INTERFACE
#include "gospl_driver/gospl-driver.hpp"
#endif

namespace {
#ifdef ACC
inline void mpi_cuda_check(cudaError_t status) {
    if(status!=cudaSuccess)die(EXIT_RUNTIME_RESOURCE,cudaGetErrorString(status));
}

// GPU pack/unpack storage paired with pinned HOST storage for ordinary MPI.
// The MPI transport never receives a managed or device pointer in this mode.
// Capacity persists across timesteps; ownership moves when the peer vector grows.
class MpiGpuBuffer {
public:
    MpiGpuBuffer() = default;
    ~MpiGpuBuffer() {release();}
    MpiGpuBuffer(const MpiGpuBuffer&) = delete;
    MpiGpuBuffer& operator=(const MpiGpuBuffer&) = delete;
    MpiGpuBuffer(MpiGpuBuffer&& other) noexcept {swap(other);}
    MpiGpuBuffer& operator=(MpiGpuBuffer&& other) noexcept {
        if(this!=&other){release();swap(other);}return *this;
    }
    void resize(std::size_t n) {
        if(n>capacity_) {
            release();
            mpi_cuda_check(cudaMalloc(reinterpret_cast<void**>(&device_),n*sizeof(double)));
            mpi_cuda_check(cudaMallocHost(reinterpret_cast<void**>(&host_),n*sizeof(double)));
            capacity_=n;
        }
        size_=n;
    }
    double* device() {return device_;}
    double* host() {return host_;}
    std::size_t size() const {return size_;}
    void download() {if(size_)mpi_cuda_check(cudaMemcpy(host_,device_,size_*sizeof(double),cudaMemcpyDeviceToHost));}
    void upload() {if(size_)mpi_cuda_check(cudaMemcpy(device_,host_,size_*sizeof(double),cudaMemcpyHostToDevice));}
private:
    double *device_=nullptr,*host_=nullptr;
    std::size_t size_=0,capacity_=0;
    void release() noexcept {
        if(device_)cudaFree(device_);
        if(host_)cudaFreeHost(host_);
        device_=host_=nullptr;size_=capacity_=0;
    }
    void swap(MpiGpuBuffer& other) noexcept {
        std::swap(device_,other.device_);std::swap(host_,other.host_);
        std::swap(size_,other.size_);std::swap(capacity_,other.capacity_);
    }
};

int selected_device = -1;
void prefetch_managed(void* pointer, std::size_t bytes) {
    if (!pointer || !bytes) return;
    cudaPointerAttributes info{};
    const cudaError_t status = cudaPointerGetAttributes(&info, pointer);
    if (status != cudaSuccess) {
        cudaGetLastError();
        return;
    }
    if (info.type != cudaMemoryTypeManaged) return;
    // CUDA 13 names the destination by a cudaMemLocation and adds a flags argument.
#if CUDART_VERSION >= 13000
    const cudaMemLocation device = {cudaMemLocationTypeDevice, selected_device};
    mpi_cuda_check(cudaMemPrefetchAsync(pointer, bytes, device, 0, 0));
#else
    mpi_cuda_check(cudaMemPrefetchAsync(pointer, bytes, selected_device, 0));
#endif
}
#endif

// A list of field arrays packed into one message, column by column.
struct Fields {
    struct Field {
        double* data;
        int stride, columns;
        bool corners;
    };
    std::array<Field,64> list{};
    int nfields = 0, columns = 0;
    void add(double_vec* values) {
        if (values) add(values->data(), values->size(), 1);
    }
    template<int N> void add(Array2D<double,N>* values) {
        if (values) add(values->data(), values->size(), N);
    }
    void add(double* data, int rows, int cols, bool corners = false) {
        if (nfields == int(list.size())) die(EXIT_INTERNAL_ASSERT, "too many MPI fields");
        list[nfields++] = {data, rows, cols, corners};
        columns += cols;
    }
};

Fields node_fields(Variables& var) {
    Fields fields;
#define ADD_FIELD(x, ...) fields.add(var.x);
    MPI_NODE_VECTORS(ADD_FIELD)
    MPI_NODE_ARRAYS(ADD_FIELD)
#undef ADD_FIELD
    return fields;
}

Fields element_fields(Variables& var) {
    Fields fields;
#define ADD_FIELD(x, ...) fields.add(var.x);
    MPI_ELEMENT_VECTORS(ADD_FIELD)
    MPI_ELEMENT_ARRAYS(ADD_FIELD)
#undef ADD_FIELD
#define ADD_CORNERS(x, ...) if (var.x) fields.add(var.x->data(), var.nelem, NODES_PER_ELEM, true);
    MPI_ELEMENT_CORNERS(ADD_CORNERS)
#undef ADD_CORNERS
    return fields;
}

void pack(const Fields& fields, const int_vec& rows, mpi_host_vector<double>& out) {
    out.resize(std::size_t(rows.size()) * fields.columns);
    std::size_t offset = 0;
    if (rows.empty()) return;
    for (int i=0; i<fields.nfields; ++i) {
        const auto& field = fields.list[i];
        if (field.corners) {
            for (std::size_t j = 0; j < rows.size(); ++j)
                std::copy_n(field.data + rows[j]*field.columns, field.columns, out.data() + offset + j*field.columns);
        } else
            mpi_pack_columns(field.data, field.stride, field.columns, rows.data(), rows.size(), out.data() + offset);
        offset += std::size_t(rows.size()) * field.columns;
    }
}

void unpack(const Fields& fields, const int* rows, int nrows, const double* in) {
    std::size_t offset = 0;
    if (!nrows) return;
    for (int i=0; i<fields.nfields; ++i) {
        const auto& field = fields.list[i];
        if (field.corners) {
            for (int j = 0; j < nrows; ++j)
                std::copy_n(in + offset + j*field.columns, field.columns, field.data + rows[j]*field.columns);
        } else
            mpi_unpack_columns(field.data, field.stride, field.columns, rows, nrows, in + offset);
        offset += std::size_t(nrows) * field.columns;
    }
}

#ifdef ACC
void pack_device(const Fields& fields, const int_vec& rows, MpiGpuBuffer& out) {
    out.resize(std::size_t(rows.size()) * fields.columns);
    std::size_t offset = 0;
    if (rows.empty()) return;
    for (int i=0; i<fields.nfields; ++i) {
        const auto& field = fields.list[i];
        mpi_pack_columns<true>(field.data, field.stride, field.columns,
                               rows.data(), rows.size(), out.device() + offset);
        offset += std::size_t(rows.size()) * field.columns;
    }
    out.download();
}

void unpack_device(const Fields& fields, const int_vec& rows, MpiGpuBuffer& in) {
    if (rows.empty()) return;
    in.upload();
    std::size_t offset = 0;
    for (int i=0; i<fields.nfields; ++i) {
        const auto& field = fields.list[i];
        mpi_unpack_columns<true>(field.data, field.stride, field.columns,
                                 rows.data(), rows.size(), in.device() + offset);
        offset += std::size_t(rows.size()) * field.columns;
    }
}
#endif

int count(std::size_t entries) {
    if (entries > INT_MAX) die(EXIT_RUNTIME_RESOURCE, "MPI message exceeds INT_MAX entries");
    return entries;
}

// The packed fields of one mesh row as one MPI element, so counts and displacements are
// row counts. A gather counts each owned row once, so they fit in an int as the mesh's node
// and element counts do; counted in doubles, a gather of the whole mesh would not.
class MpiRows {
public:
    explicit MpiRows(int columns, MPI_Datatype entry = MPI_DOUBLE) {
        MPI_Type_contiguous(columns, entry, &type_);
        MPI_Type_commit(&type_);
    }
    ~MpiRows() { MPI_Type_free(&type_); }
    MpiRows(const MpiRows&) = delete;
    MpiRows& operator=(const MpiRows&) = delete;
    MPI_Datatype type() const { return type_; }
private:
    MPI_Datatype type_;
};

void metadata(MpiState& state, Variables& var) {
#define ARCHIVE(x) state.value(var.x)
    ARCHIVE(time);
    ARCHIVE(last_remesh_time);
    ARCHIVE(dt);
    ARCHIVE(steps);
    ARCHIVE(nremesh);
    ARCHIVE(max_vbc_val);
    ARCHIVE(max_global_vel_mag);
    ARCHIVE(global_dt_min);
    ARCHIVE(compensation_pressure);
    {   // the side-wall support (init()), fixed for the run: a rank builds its tables from root's
        // surface profiles once, at its first distribute(), and keeps them
        double_vec side;
        if (!state.reading() && var.side_reference) side = var.side_reference->pack();
        state.value(side);
        if (state.reading() && !side.empty() && !var.side_reference) {
            var.side_reference = new SurfaceReference;
            var.side_reference->unpack(side);
        }
    }
    ARCHIVE(bottom_temperature);
    ARCHIVE(nnode);
    ARCHIVE(nelem);
    ARCHIVE(PT_initial_residual_max);
    ARCHIVE(PT_skip_scale_update);
    ARCHIVE(PT_force_residual_valid);
    ARCHIVE(info_display_next_step);
    // Every rank reads the mechanical and hydraulic BCs into param.bc.
    for (int i=0; i<nbdrytypes; ++i) {
        state.value(var.bnodes[i]);
        state.value(var.bfacets[i]);
    }
    for (int i=0; i<nbdrytypes*nbdrytypes; ++i) state.value(var.edge_slot[i]);
    ARCHIVE(bnormals);
    ARCHIVE(bcflag);
    ARCHIVE(edge_vec);
    ARCHIVE(vbc_vertical_div_x0);
    ARCHIVE(vbc_vertical_div_x1);
    ARCHIVE(vbc_vertical_ratio_x0);
    ARCHIVE(vbc_vertical_ratio_x1);
    state.value(var.surfinfo.max_surf_vel);
    // Each rank holds the fluid and energy sums of the last accepted step.
    ARCHIVE(fluid_balance);
    ARCHIVE(energy_balance);
    ARCHIVE(split_energy_balance);
    ARCHIVE(fluid_reference_temperature);
    ARCHIVE(fluid_pressure_consumed);
    // Sources fixed in the material, in elements of the whole mesh; each rank finds its own.
    for (PointSourceOwners* owners : {&var.fluid_points, &var.heat_points}) {
        state.value(owners->element);
        state.value(owners->weight);
    }
#undef ARCHIVE
}

void local_archive(MpiState& state, Variables& var) {
    metadata(state, var);
#define ARCHIVE(x) state.value(var.x);
#define ARCHIVE_ROW(x, ...) ARCHIVE(x)
    MPI_NODE_VECTORS(ARCHIVE_ROW)
    MPI_NODE_ARRAYS(ARCHIVE_ROW)
    MPI_ELEMENT_VECTORS(ARCHIVE_ROW)
    MPI_ELEMENT_ARRAYS(ARCHIVE_ROW)
    MPI_ELEMENT_CORNERS(ARCHIVE_ROW)
    MPI_IMMUTABLE_ELEMENT_TABLES(ARCHIVE_ROW)
#undef ARCHIVE_ROW
    ARCHIVE(connectivity)
    ARCHIVE(elemmarkers)
    ARCHIVE(top_elems)
    ARCHIVE(ntop_elems)
    ARCHIVE(surfinfo.top_nodes)
    ARCHIVE(surfinfo.ntop)
    ARCHIVE(surfinfo.dh)
    ARCHIVE(surfinfo.dhacc)
    ARCHIVE(surfinfo.edvacc_surf)
#undef ARCHIVE
    state.value(var.support.arr_data);
    state.value(var.support.idx_data);
    state.value(var.support.lidx_data);
    var.support.rebind();
}

void release(Variables& var) {
    delete var.mat;
    var.mat = nullptr;
#define RELEASE(x)        \
    delete var.x;         \
    var.x = nullptr;
#define RELEASE_ROW(x, ...) RELEASE(x)
    MPI_NODE_VECTORS(RELEASE_ROW)
    MPI_NODE_ARRAYS(RELEASE_ROW)
    MPI_ELEMENT_VECTORS(RELEASE_ROW)
    MPI_ELEMENT_ARRAYS(RELEASE_ROW)
    MPI_ELEMENT_CORNERS(RELEASE_ROW)
    MPI_IMMUTABLE_ELEMENT_TABLES(RELEASE_ROW)
#undef RELEASE_ROW
    RELEASE(connectivity)
    RELEASE(elemmarkers)
    RELEASE(bnormals)
    RELEASE(bcflag)
    RELEASE(top_elems)
    RELEASE(surfinfo.top_nodes)
    RELEASE(surfinfo.dh)
    RELEASE(surfinfo.dhacc)
    RELEASE(surfinfo.edvacc_surf)
    RELEASE(surfinfo.top_facet_elems)
    RELEASE(surfinfo.elem_and_nodes)
    RELEASE(surfinfo.total_dx)
    RELEASE(surfinfo.total_slope)
    RELEASE(fluid_balance)
    RELEASE(energy_balance)
    RELEASE(connectivity_surface)
    RELEASE(old_temperature)
    RELEASE(ntmp)
    RELEASE(etmp)
    RELEASE(etmp_int)
    RELEASE(tmp_result)
#undef RELEASE
    for (int i=0; i<nbdrytypes; ++i) {
        delete var.bnodes[i];
        delete var.bfacets[i];
        var.bnodes[i] = nullptr;
        var.bfacets[i] = nullptr;
    }
}

template<class T> void select(const std::vector<T>* src, std::vector<T>*& dst, const int_vec& ids) {
    if (!src) {
        delete dst;
        dst = nullptr;
        return;
    }
    if (!dst) dst = new std::vector<T>;
    dst->resize(ids.size());
    for (int i=0; i<int(ids.size()); ++i) (*dst)[i] = (*src)[ids[i]];
}

template<class T, int N> void select(const Array2D<T,N>* src, Array2D<T,N>*& dst, const int_vec& ids) {
    if (!src) {
        delete dst;
        dst = nullptr;
        return;
    }
    if (!dst) dst = new Array2D<T,N>;
    dst->resize(ids.size(), false);
    for (int d=0; d<N; ++d) {
        for (int i=0; i<int(ids.size()); ++i) (*dst)[i][d] = (*src)[ids[i]][d];
    }
}

template<class T, int N> void copy(const Array2D<T,N>* src, Array2D<T,N>*& dst) {
    if (!src) {
        delete dst;
        dst = nullptr;
        return;
    }
    if (!dst) dst = new Array2D<T,N>;
    dst->resize(src->size(), false);
    std::copy(src->data(), src->data() + src->num_elements(), dst->data());
}

// Build the compact state of one partition from the root's global mesh.
void make_local(const Variables& global, const MpiPartition& partition, Variables& var) {
#define COPY(x) var.x = global.x
    COPY(time);
    COPY(last_remesh_time);
    COPY(dt);
    COPY(steps);
    COPY(nremesh);
    COPY(max_vbc_val);
    COPY(max_global_vel_mag);
    COPY(global_dt_min);
    COPY(compensation_pressure);
    COPY(side_reference);   // shared with root's mesh: no kernel writes it
    COPY(bottom_temperature);
    COPY(PT_initial_residual_max);
    COPY(PT_skip_scale_update);
    COPY(PT_force_residual_valid);
    COPY(info_display_next_step);
    COPY(edge_vec);
    COPY(vbc_vertical_div_x0);
    COPY(vbc_vertical_div_x1);
    COPY(vbc_vertical_ratio_x0);
    COPY(vbc_vertical_ratio_x1);
    COPY(surfinfo.max_surf_vel);
    COPY(fluid_reference_temperature);
    COPY(fluid_pressure_consumed);
    COPY(split_energy_balance);
    COPY(fluid_points);
    COPY(heat_points);
#undef COPY
    var.nnode = partition.nodes.size();
    var.nelem = partition.elements.size();
#define SELECT_NODES(x, ...) select(global.x, var.x, partition.nodes);
    MPI_NODE_VECTORS(SELECT_NODES)
    MPI_NODE_ARRAYS(SELECT_NODES)
#undef SELECT_NODES
#define SELECT_ELEMENTS(x) select(global.x, var.x, partition.elements);
#define SELECT_ELEMENT_ROW(x, ...) SELECT_ELEMENTS(x)
    MPI_ELEMENT_VECTORS(SELECT_ELEMENT_ROW)
    MPI_ELEMENT_ARRAYS(SELECT_ELEMENT_ROW)
    if (global.new_porosity_at_vertex) {
        if (!var.new_porosity_at_vertex) var.new_porosity_at_vertex = new double_vec;
        var.new_porosity_at_vertex->resize(std::size_t(var.nelem)*NODES_PER_ELEM);
        for (int e = 0; e < var.nelem; ++e)
            std::copy_n(global.new_porosity_at_vertex->data() + partition.elements[e]*NODES_PER_ELEM,
                        NODES_PER_ELEM, var.new_porosity_at_vertex->data() + e*NODES_PER_ELEM);
    }
    MPI_IMMUTABLE_ELEMENT_TABLES(SELECT_ELEMENT_ROW)
#undef SELECT_ELEMENT_ROW
    SELECT_ELEMENTS(connectivity)
    SELECT_ELEMENTS(elemmarkers)
#undef SELECT_ELEMENTS
    for (int e=0; e<var.nelem; ++e) {
        for (int j=0; j<NODES_PER_ELEM; ++j)
            (*var.connectivity)[e][j] = partition.node_local.at((*var.connectivity)[e][j]);
    }
    select(global.bcflag, var.bcflag, partition.nodes);
    copy(global.bnormals, var.bnormals);
    for (int i=0; i<nbdrytypes; ++i) {
        if (!var.bnodes[i]) var.bnodes[i] = new int_vec;
        var.bnodes[i]->clear();
        for (int n : *global.bnodes[i]) {
            auto at = partition.node_local.find(n);
            if (at != partition.node_local.end()) var.bnodes[i]->push_back(at->second);
        }
        if (!var.bfacets[i]) var.bfacets[i] = new std::vector<std::pair<int,int>>;
        var.bfacets[i]->clear();
        for (auto facet : *global.bfacets[i]) {
            auto at = partition.element_local.find(facet.first);
            if (at != partition.element_local.end()) var.bfacets[i]->emplace_back(at->second, facet.second);
        }
    }
    // The surface accumulators of these top facets and nodes: the ranks carry them between
    // root's collections (MpiOp::SurfaceTopography).
    if (!var.surfinfo.edvacc_surf) var.surfinfo.edvacc_surf = new double_vec;
    var.surfinfo.edvacc_surf->clear();
    for (std::size_t g=0; g<global.bfacets[iboundz1]->size(); ++g) {
        if (partition.element_local.count((*global.bfacets[iboundz1])[g].first))
            var.surfinfo.edvacc_surf->push_back((*global.surfinfo.edvacc_surf)[g]);
    }
    select(global.surfinfo.dhacc, var.surfinfo.dhacc, partition.nodes);
    for (auto field : {&Variables::fluid_balance, &Variables::energy_balance}) {
        auto &dst = var.*field;
        if (global.*field) {
            if (!dst) dst = new double_vec;
            *dst = *(global.*field);
        } else {
            delete dst;
            dst = nullptr;
        }
    }
    std::copy(global.edge_slot, global.edge_slot + nbdrytypes*nbdrytypes, var.edge_slot);
    // Copy each support in GLOBAL element order, including full stars of owned nodes.
    var.support.idx_data.assign(var.nnode+1, 0);
    var.support.arr_data.clear();
    var.support.lidx_data.clear();
    for (int n=0; n<var.nnode; ++n) {
        int global_node = partition.nodes[n];
        const int* patch = global.support.patch(global_node);
        const int* local_index = global.support.local(global_node);
        for (int i=0; i<global.support.size(global_node); ++i) {
            auto at = partition.element_local.find(patch[i]);
            if (at != partition.element_local.end()) {
                var.support.arr_data.push_back(at->second);
                var.support.lidx_data.push_back(local_index[i]);
            }
            else if (n < partition.owned_nodes) die(EXIT_INTERNAL_ASSERT, "owned node has an incomplete support");
        }
        var.support.idx_data[n+1] = var.support.arr_data.size();
    }
    var.support.rebind();
    if (!var.top_elems) var.top_elems = new int_vec;
    var.top_elems->clear();
    // Surface history is corrected by the element owner and shared by halo exchange.
    if (global.top_elems) {
        for (int id : *global.top_elems) {
            auto at = partition.element_local.find(id);
            if (at != partition.element_local.end() && at->second < partition.owned_elements)
                var.top_elems->push_back(at->second);
        }
    }
    var.ntop_elems = var.top_elems->size();
    if (!var.surfinfo.top_nodes) var.surfinfo.top_nodes = new int_vec;
    var.surfinfo.top_nodes->clear();
    if (!var.surfinfo.dh) var.surfinfo.dh = new double_vec;
    var.surfinfo.dh->clear();
    if (global.surfinfo.top_nodes) {
        for (int g=0; g<global.surfinfo.ntop; ++g) {
            auto at = partition.node_local.find((*global.surfinfo.top_nodes)[g]);
            if (at != partition.node_local.end()) {
                var.surfinfo.top_nodes->push_back(at->second);
                var.surfinfo.dh->push_back((*global.surfinfo.dh)[g]);
            }
        }
    }
    var.surfinfo.ntop = var.surfinfo.top_nodes->size();
}

const char* op_name(MpiOp op) {
    switch (op) {
#define OP_NAME(x) case MpiOp::x: return #x
        OP_NAME(State);
        OP_NAME(Temperature);
        OP_NAME(PorePressure);
        OP_NAME(PoreStart);
        OP_NAME(Porosity);
        OP_NAME(FluidStep);
        OP_NAME(SurfaceExchange);
        OP_NAME(FluidContent);
        OP_NAME(ShearHeat);
        OP_NAME(StrainRate);
        OP_NAME(Stress);
        OP_NAME(Force);
        OP_NAME(Velocity);
        OP_NAME(Coordinate);
        OP_NAME(Rotation);
        OP_NAME(Volume);
        OP_NAME(Dvoldt);
        OP_NAME(Edvoldt);
        OP_NAME(Nmd);
        OP_NAME(Mass);
        OP_NAME(MassFixedHydraulics);
        OP_NAME(TimeStep);
        OP_NAME(OldMeanStress);
        OP_NAME(VelocityBC);
        OP_NAME(Residual);
        OP_NAME(PhysicalPT);
        OP_NAME(InitialPT);
        OP_NAME(Surface);
        OP_NAME(SurfaceTopography);
        OP_NAME(Remesh);
        OP_NAME(PhaseChange);
        OP_NAME(PrescribedSlip);
        OP_NAME(Collect);
        OP_NAME(Geometry);
        OP_NAME(Boundary);
        OP_NAME(Sample);
        OP_NAME(Average);
        OP_NAME(Metrics);
        OP_NAME(Report);
        OP_NAME(Stop);
        OP_NAME(Count);
#undef OP_NAME
    }
    return "unknown";
}

// Management operations run on root's global mesh, not in compact kernels.
bool management(MpiOp op) {
    return op == MpiOp::State || op == MpiOp::Remesh || op == MpiOp::Surface || op == MpiOp::PhaseChange ||
           op == MpiOp::PrescribedSlip || op == MpiOp::Report || op == MpiOp::Collect ||
           op == MpiOp::Geometry || op == MpiOp::Boundary || op == MpiOp::Sample;
}

// Mesh checks and requested surface reports run the surface processes on root's whole
// surface state; on other steps options 0 and 1 leave the surface elements to the ranks.
bool whole_surface_step(const Param& param, const Variables& var) {
    const bool surface_report = NDIMS == 2 && param.control.is_reporting_terrigenous_info &&
        var.steps != 0 && var.steps % 10000 == 0;
    return var.steps % param.mesh.quality_check_step_interval == 0 || surface_report;
}

// Root broadcasts one command per operation; workers mirror its scalars.
struct Command {
    int operation, steps;
    double time, dt, motion_dt, max_vbc, max_vel, global_dt, surface_vel, argument;
    bool hydraulic, body_adjustment;
};
}

int mpi_launcher_rank() {
    for (const char* name : {"OMPI_COMM_WORLD_RANK", "PMIX_RANK", "PMI_RANK", "SLURM_PROCID"}) {
        const char* value = std::getenv(name);
        if (value) return std::atoi(value);
    }
    return 0;
}

void mpi_select_device() {
#ifdef ACC
    if (selected_device >= 0) return;
    const char* local = std::getenv("OMPI_COMM_WORLD_LOCAL_RANK");
    if (!local) local = std::getenv("MPI_LOCALRANKID");
    if (!local) local = std::getenv("PMI_LOCAL_RANK");
    const int index = local ? std::atoi(local) : 0;
    const int devices = acc_get_num_devices(acc_device_nvidia);
    if (index < 0 || index >= devices)
        die(EXIT_RUNTIME_RESOURCE, "GPU MPI runs local rank N on visible device N: every rank on a host "
            "must see the same NVIDIA devices, at least one per rank");
    acc_set_device_num(index, acc_device_nvidia);
    acc_init(acc_device_nvidia);
    selected_device = index;
#endif
}

struct MpiSimulation::Impl {
    explicit Impl(Param& parameters) : param(parameters) {
        local.func_time = {};
        packing.func_time = {};
    }
    ~Impl() {
        release(local);
        release(packing);
    }
    Param& param;
    Variables* master = nullptr;
    Variables local{}, packing{};
    MpiPartition part;
    std::vector<MpiPartition> parts; // only rank zero retains global partition maps
    struct Buffers {
        double_vec send, recv;
        int_vec active_send, active_recv;
#ifdef ACC
        MpiGpuBuffer gpu_send, gpu_recv;
#endif
    };
    std::vector<Buffers> peer;
    struct StencilPeer {
        int rank;
        MpiStencilRows sending, receiving;
#ifdef ACC
        MpiGpuBuffer send, recv;
#else
        double_vec send, recv;
#endif
    };
    std::vector<StencilPeer> stencil;
    mpi_host_vector<int> layout;
    std::vector<MPI_Request> requests;
    std::vector<MpiPeerBuffer> transfers;
    int rank = 0, size = 1, global_n = 0, global_e = 0, generation = 0;
    bool active = false, inside = false;
    MpiOp current = MpiOp::State;
    double scalar = 0, measurements[2] = {};
    PTResult pt;
    HydraulicStep hydraulic_step;
    ShearHeatReport heat_report;
    std::uint64_t version = 0, root_version = 0, surface_version = ~std::uint64_t(0);
    std::uint64_t calls[int(MpiOp::Count)] = {}, payload_bytes = 0, state_bytes = 0, root_bytes = 0, all_payload_bytes = 0;
    double elapsed[int(MpiOp::Count)] = {}, communication_s = 0;
    double operation_comm[int(MpiOp::Count)] = {};
    mpi_host_vector<double> rank_profile;
    std::vector<std::pair<std::string, std::string>> runtime;
    bool pending_active = false;
    int pending = 0;
    bool pending_nodes = false, pending_subset = false;
    Fields pending_fields;
    std::uint64_t geometry_version = ~std::uint64_t(0), topography_version = ~std::uint64_t(0);
    // SurfaceTopography has changed the surface accumulators on the ranks since root last had them.
    bool surface_on_ranks = false;
    // This partition leaves some top node without its neighbors (ranks_hold_top_neighbors()).
    bool surface_on_root = false;
    // simple_diffusion() keeps a term per top facet (3D) or segment (2D) in var.etmp and
    // var.tmp_result rows. A rank's top facets can outnumber its elements, an element having
    // two, and halo exchanges read those arrays as element fields, so a rank lends it these.
    double_vec surface_etmp, surface_pores;
    elem_cache surface_terms;
    mpi_host_vector<unsigned char> bytes;
    mpi_host_vector<double> send, recv, scatter, reduced;
    mpi_host_vector<int> reduced_int, send_int, recv_int;
    int_vec counts, offsets, queries_n, queries_e;
    array_t average_coord;
    tensor_t average_strain, average_stress;
    double_vec average_plastic;
    double average_time = 0;

    void command(const Command& received) {
        local.steps = received.steps;
        local.time = received.time;
        local.dt = received.dt;
        local.motion_dt = received.motion_dt;
        local.max_vbc_val = received.max_vbc;
        local.max_global_vel_mag = received.max_vel;
        local.global_dt_min = received.global_dt;
        local.surfinfo.max_surf_vel = received.surface_vel;
        param.control.has_hydraulic_diffusion = received.hydraulic;
        param.ic.has_body_force_adjustment = received.body_adjustment;
    }

    // One line per rank after every repartition: the loads that a user reads to
    // choose a rank count.
    void report_partitions() {
        if (rank != 0) return;
        for (int r=0; r<size; ++r) {
            const auto& partition = parts[r];
            std::cout << "[mpi][partition] generation=" << generation << " step=" << master->steps << " rank=" << r
                      << " owned_nodes=" << partition.owned_nodes << " owned_elements=" << partition.owned_elements
                      << " owned_markers=" << partition.owned_markers
                      << " ghost_nodes=" << partition.nodes.size() - partition.owned_nodes
                      << " ghost_elements=" << partition.elements.size() - partition.owned_elements
                      << " neighbors=" << partition.halos.size()
                      << " interior_nodes=" << partition.interior_nodes.size()
                      << " interface_nodes=" << partition.interface_nodes.size() << '\n';
        }
    }

    void distribute(bool rebalance) {
        #pragma acc wait
        const double start = MPI_Wtime();
        if (rank == 0) {
            // Only root management changes marker composition. Refresh here,
            // before rebuilding the compact caches from the new marker counts.
            refresh_materials(*master);
            // Marker operations stay on the management mesh. Compute ranks
            // need material counts, not copies of the individual records.
            // Serial remeshing leaves this inactive hydraulic scratch array at
            // its old size. Compact selection/collection still visits it.
            if (!param.control.has_hydraulic_diffusion && master->old_mean_stress)
                master->old_mean_stress->resize(master->nelem, 0.0);
            global_n = master->nnode;
            global_e = master->nelem;
            if (rebalance || parts.empty()) {
                parts = mpi_partition_mesh(*master, size);
                ++generation;
                report_partitions();
            }
        }
        const bool gospl = param.control.surface_process_option == 11;   // works on the whole surface
        int extent[] = {global_n, global_e, rank == 0 && (gospl || !ranks_hold_top_neighbors()),
                        rank == 0 && master->mat->has_opening_material, rank == 0 && master->old_temperature,
                        rank == 0 && master->mat->active_retention};
        MPI_Bcast(extent, 6, MPI_INT, 0, MPI_COMM_WORLD);
        global_n = extent[0];
        global_e = extent[1];
        surface_on_root = extent[2];
        for (int r=0; r<size; ++r) {
            std::uint64_t nbytes = 0;
            if (rank == 0 && r) {
                // Root builds, serializes and sends the compact state of rank r.
                make_local(*master, parts[r], packing);
                MpiState state(bytes, true);
                parts[r].archive(state);
                local_archive(state, packing);
                nbytes = bytes.size();
                // One message per rank: check its size before the header goes out.
                const int message = count(nbytes);
                MPI_Send(&nbytes, 1, MPI_UINT64_T, r, 20, MPI_COMM_WORLD);
                MPI_Send(bytes.data(), message, MPI_BYTE, r, 21, MPI_COMM_WORLD);
                state_bytes += nbytes;
            }
            if (rank == r) {
                if (r) {
                    MPI_Recv(&nbytes, 1, MPI_UINT64_T, 0, 20, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    const int message = count(nbytes);
                    bytes.resize(nbytes);
                    MPI_Recv(bytes.data(), message, MPI_BYTE, 0, 21, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    MpiState state(bytes, false);
                    part.archive(state);
                    local_archive(state, local);
                    state.finish();
                } else {
                    part = parts[0];
                    make_local(*master, part, local);
                }
                // The step baseline is local scratch. After remeshing the
                // old node IDs no longer index the current temperature.
                if (extent[4]) {
                    if (!local.old_temperature) local.old_temperature = new double_vec;
                    *local.old_temperature = *local.temperature;
                }
                if (!local.ntmp) local.ntmp = new double_vec;
                if (!local.etmp) local.etmp = new double_vec;
                if (!local.etmp_int) local.etmp_int = new int_vec;
                if (!local.tmp_result) local.tmp_result = new elem_cache;
                local.ntmp->resize(local.nnode);
                local.etmp->resize(local.nelem);
                local.etmp_int->resize(local.nelem);
                local.tmp_result->resize(local.nelem, false);
                // The properties weight by the fractions table they are built with, and
                // the table reaches the ranks at the first remesh that creates it.
                if (local.mat && local.mat->fractions() != local.material_fractions) {
                    delete local.mat;
                    local.mat = nullptr;
                }
                if (!local.mat) local.mat = new MatProps(param, local);
                else local.mat->refresh_elem_cache();
                local.mat->active_retention = extent[5];
                // All ranks participate in draining-time reductions, including
                // those without a local opening and those with no owned rows.
                local.mat->has_opening_material = extent[3];
                local.mpi = master ? master->mpi : local.mpi;
                if (param.control.surface_process_option == 1 && !surface_on_root) index_local_surface();
            }
        }
        peer.resize(part.halos.size());
        requests.resize(2*part.halos.size());
        transfers.resize(part.halos.size());
#ifdef ACC
        // Host MMG/management may resize every array. Rebind the compact state
        // first, then place managed payloads on this rank's GPU before timesteps.
        Fields local_node_fields = node_fields(local);
        Fields local_element_fields = element_fields(local);
        for (const Fields* fields : {&local_node_fields, &local_element_fields}) {
            for (int i=0; i<fields->nfields; ++i) {
                const auto& field = fields->list[i];
                prefetch_managed(field.data, std::size_t(field.stride) * field.columns * sizeof(double));
            }
        }
        prefetch_managed(local.connectivity->data(), local.connectivity->num_elements() * sizeof(int));
        prefetch_managed(local.bcflag->data(), local.bcflag->size() * sizeof(uint));
        for (const int_vec* ids : {&local.support.arr_data, &local.support.idx_data, &local.support.lidx_data,
                                   &part.interior_nodes, &part.interface_nodes, local.top_elems, local.surfinfo.top_nodes})
            prefetch_managed(const_cast<int*>(ids->data()), ids->size() * sizeof(int));
        mpi_cuda_check(cudaDeviceSynchronize());
#endif
        // Redistribution finishes a mutating command; root stays current when
        // execute() advances the command version on return.
        root_version = version + 1;
        surface_version = geometry_version = topography_version = ~std::uint64_t(0);
        surface_on_ranks = false;
        communication_s += MPI_Wtime() - start;
    }

    // Collect owned rows (all, surface only, or queried IDs) of each rank onto root.
    void gather_rows(bool nodes, const Fields& from, const Fields& to, bool surface=false, const int_vec* query=nullptr) {
        #pragma acc wait
        int_vec rows, global_rows;
        const int_vec* local_rows = nodes ? &part.node_rows : &part.element_rows;
        if (surface) local_rows = nodes ? &part.surface_owned_nodes : &part.surface_owned_elements;
        if (query) {
            const auto& local_ids = nodes ? part.node_local : part.element_local;
            const int owned = nodes ? part.owned_nodes : part.owned_elements;
            for (int id : *query) {
                auto at = local_ids.find(id);
                if (at != local_ids.end() && at->second < owned) rows.push_back(at->second);
            }
            local_rows = &rows;
        }
        pack(from, *local_rows, send);
        if (rank == 0) {
            counts.assign(size, 0);
            offsets.assign(size, 0);
            for (int r=0; r<size; ++r) {
                const auto& partition = parts[r];
                int nrows = nodes ? partition.owned_nodes : partition.owned_elements;
                if (surface && !query) {
                    const auto& selected = nodes ? partition.surface_owned_nodes : partition.surface_owned_elements;
                    const auto& ids = nodes ? partition.nodes : partition.elements;
                    nrows = selected.size();
                    for (int i : selected) global_rows.push_back(ids[i]);
                }
                if (query) {
                    nrows = 0;
                    const auto& local_ids = nodes ? partition.node_local : partition.element_local;
                    const int owned = nodes ? partition.owned_nodes : partition.owned_elements;
                    for (int id : *query) {
                        auto at = local_ids.find(id);
                        if (at != local_ids.end() && at->second < owned) {
                            ++nrows;
                            global_rows.push_back(id);
                        }
                    }
                }
                counts[r] = nrows;
                if (r) offsets[r] = offsets[r-1] + counts[r-1];
            }
            recv.resize((std::size_t(offsets.back()) + counts.back()) * from.columns);
        }
        const MpiRows row(from.columns);
        double start = MPI_Wtime();
        MPI_Gatherv(send.data(), int(local_rows->size()), row.type(), recv.data(), counts.data(), offsets.data(),
                    row.type(), 0, MPI_COMM_WORLD);
        communication_s += MPI_Wtime() - start;
        std::size_t row_start = 0;
        if (rank == 0) {
            for (int r=0; r<size; ++r) {
                const auto& ids = nodes ? parts[r].nodes : parts[r].elements;
                const int nrows = counts[r];
                if (nrows) unpack(to, surface || query ? global_rows.data() + row_start : ids.data(), nrows,
                                  recv.data() + std::size_t(offsets[r]) * from.columns);
                row_start += nrows;
                if (r) root_bytes += std::uint64_t(counts[r]) * from.columns * sizeof(double);
            }
        }
    }

    // Send root's selected fields to every rank that holds their rows.
    void scatter_rows(bool nodes, bool surface, const Fields& from, const Fields& to) {
        #pragma acc wait
        const auto& local_rows = nodes ? part.surface_nodes : part.surface_elements;
        const int nrows = surface ? local_rows.size() : (nodes ? local.nnode : local.nelem);
        if (rank == 0) {
            counts.assign(size, 0);
            offsets.assign(size, 0);
            scatter.clear();
            // A ghost row goes to every rank that holds it, so the rows sent can outnumber
            // the mesh's rows: sum them wide and check each displacement.
            std::size_t rows_before = 0;
            for (int r=0; r<size; ++r) {
                const auto& partition = parts[r];
                const auto& ids = nodes ? partition.nodes : partition.elements;
                const int_vec* rows = &ids;
                int_vec global_rows;
                if (surface) {
                    const auto& selected = nodes ? partition.surface_nodes : partition.surface_elements;
                    for (int i : selected) global_rows.push_back(ids[i]);
                    rows = &global_rows;
                }
                pack(from, *rows, send);
                counts[r] = count(rows->size());
                offsets[r] = count(rows_before);
                rows_before += rows->size();
                scatter.insert(scatter.end(), send.begin(), send.end());
                if (r) root_bytes += send.size() * sizeof(double);
            }
        }
        recv.resize(std::size_t(nrows) * to.columns);
        const MpiRows row(to.columns);
        double start = MPI_Wtime();
        MPI_Scatterv(scatter.data(), counts.data(), offsets.data(), row.type(), recv.data(), nrows,
                     row.type(), 0, MPI_COMM_WORLD);
        communication_s += MPI_Wtime() - start;
        if (surface) {
            unpack(to, local_rows.data(), nrows, recv.data());
        } else if (nrows) {
            // The full partition is packed in compact row order, column by column.
            std::size_t offset = 0;
            for (int i=0; i<to.nfields; ++i) {
                const auto& field = to.list[i];
                const std::size_t entries = std::size_t(nrows) * field.columns;
                std::copy_n(recv.data() + offset, entries, field.data);
                offset += entries;
            }
        }
    }

    void full() {
        if (root_version == version) return;
        Fields root_node_fields, root_element_fields;
        if (rank == 0) {
            root_node_fields = node_fields(*master);
            root_element_fields = element_fields(*master);
        }
        gather_rows(true, node_fields(local), root_node_fields);
        gather_rows(false, element_fields(local), root_element_fields);
        if (surface_on_ranks) collect_surface();
        if (rank == 0) {
            if (master->fluid_balance && local.fluid_balance) *master->fluid_balance = *local.fluid_balance;
            master->fluid_pressure_consumed = local.fluid_pressure_consumed;
            if (master->energy_balance) {
                *master->energy_balance = *local.energy_balance;
                master->split_energy_balance = local.split_energy_balance;
            }
        }
        root_version = version;
    }

    void geometry() {
        if (geometry_version == version || root_version == version) return;
        Fields root_node_fields, root_element_fields, local_node_fields, local_element_fields;
        local_node_fields.add(local.coord);
        local_element_fields.add(local.volume);
        if (rank == 0) {
            root_node_fields.add(master->coord);
            root_element_fields.add(master->volume);
        }
        gather_rows(true, local_node_fields, root_node_fields);
        gather_rows(false, local_element_fields, root_element_fields);
        geometry_version = version;
    }

    // What phase_changes() reads on root's mesh: coordinates, temperature, stress, the
    // plane-strain syy; with partial saturation also the pore pressure, which
    // check_saturation_phase_change() reads there afterwards.
    void phase_inputs() {
        if (root_version == version) return;
        const bool pressure = local.mat->has_partial_saturation;
        Fields root_node_fields, root_element_fields, local_node_fields, local_element_fields;
        local_node_fields.add(local.coord);
        local_node_fields.add(local.temperature);
        if (pressure) local_node_fields.add(local.ppressure);
        local_element_fields.add(local.stress);
        if (param.mat.is_plane_strain) local_element_fields.add(local.stressyy);
        if (rank == 0) {
            root_node_fields.add(master->coord);
            root_node_fields.add(master->temperature);
            if (pressure) root_node_fields.add(master->ppressure);
            root_element_fields.add(master->stress);
            if (param.mat.is_plane_strain) root_element_fields.add(master->stressyy);
        }
        gather_rows(true, local_node_fields, root_node_fields);
        gather_rows(false, local_element_fields, root_element_fields);
    }

    // Send root's fractions to every rank holding those cells, ghosts included.
    void scatter_material_fractions(bool surface_only = false) {
        const int nmat = param.mat.nmat;
        const int nlocal = surface_only ? part.surface_elements.size() : local.nelem;
        recv.resize(std::size_t(nlocal) * nmat);
        if (rank == 0) {
            counts.assign(size, 0);
            offsets.assign(size, 0);
            send.clear();
            std::size_t rows_before = 0;
            for (int r=0; r<size; ++r) {
                const auto& partition = parts[r];
                const int nrows = surface_only ? partition.surface_elements.size() : partition.elements.size();
                for (int i=0; i<nrows; ++i) {
                    const int e = partition.elements[surface_only ? partition.surface_elements[i] : i];
                    const auto& fractions = (*master->material_fractions)[e];
                    send.insert(send.end(), fractions.begin(), fractions.end());
                }
                counts[r] = nrows;
                offsets[r] = count(rows_before);
                rows_before += nrows;
                if (r) root_bytes += std::uint64_t(nrows) * nmat * sizeof(double);
            }
        }
        const MpiRows row(nmat, MPI_DOUBLE);
        const double start = MPI_Wtime();
        MPI_Scatterv(send.data(), counts.data(), offsets.data(), row.type(), recv.data(),
                     nlocal, row.type(), 0, MPI_COMM_WORLD);
        communication_s += MPI_Wtime() - start;
        for (int i=0; i<nlocal; ++i) {
            const int e = surface_only ? part.surface_elements[i] : i;
            std::copy_n(recv.begin() + std::size_t(i) * nmat, nmat, (*local.material_fractions)[e].begin());
        }
    }

    // A change confined to one partition can change the width of every
    // hydraulic halo. Agree on it at material updates, outside subcycling.
    void refresh_hydraulic_flags() {
        if (!local.mat->has_partial_saturation && !(local.new_porosity_at_vertex && param.mat.nmat > 1)) return;
        int active[] = {rank == 0 && master->mat->active_retention,
                        rank == 0 && master->mat->has_opening_material};
        MPI_Bcast(active, 2, MPI_INT, 0, MPI_COMM_WORLD);
        local.mat->active_retention = active[0];
        local.mat->has_opening_material = active[1];
    }

    // Send every rank root's material counts for the elements it holds, ghosts included.
    void scatter_elemmarkers() {
        const int nmat = param.mat.nmat;
        recv_int.resize(std::size_t(local.nelem) * nmat);
        if (rank == 0) {
            refresh_materials(*master);
            counts.assign(size, 0);
            offsets.assign(size, 0);
            send_int.clear();
            // Ghost rows go to every rank that holds them.
            std::size_t rows_before = 0;
            for (int r=0; r<size; ++r) {
                const auto& elements = parts[r].elements;
                for (int e : elements)
                    send_int.insert(send_int.end(), (*master->elemmarkers)[e].begin(), (*master->elemmarkers)[e].end());
                counts[r] = count(elements.size());
                offsets[r] = count(rows_before);
                rows_before += elements.size();
                if (r) root_bytes += std::uint64_t(elements.size()) * nmat * sizeof(int);
            }
        }
        const MpiRows row(nmat, MPI_INT);
        const double start = MPI_Wtime();
        MPI_Scatterv(send_int.data(), counts.data(), offsets.data(), row.type(), recv_int.data(),
                     local.nelem, row.type(), 0, MPI_COMM_WORLD);
        communication_s += MPI_Wtime() - start;
        for (int e=0; e<local.nelem; ++e)
            std::copy_n(recv_int.begin() + std::size_t(e) * nmat, nmat, (*local.elemmarkers)[e].begin());
        local.mat->refresh_elem_cache();
    }

    Fields surface_node_fields(Variables& var) {
        Fields fields;
        fields.add(var.coord);
        if (var.material_fractions && param.control.surface_process_option == 1 &&
            param.control.has_hydraulic_diffusion) {
            fields.add(var.ppressure);
            fields.add(var.pending_pressure_drop);
        }
        return fields;
    }

    Fields surface_element_fields(Variables& var) {
        Fields fields;
        fields.add(var.volume);
        fields.add(var.plstrain);
        fields.add(var.plastic_pore_content);
        fields.add(var.pending_plastic_pore_content);
        fields.add(var.stress);
        fields.add(var.strain);
        fields.add(var.strain_rate);
        if (var.material_fractions && param.control.surface_process_option == 1) {
            if (var.fixed_stress_buffer) fields.add(var.volume_old);
            fields.add(var.porosity);
            fields.add(var.pore_strain);
            fields.add(var.structural_porosity);
            fields.add(var.recoverable_dilation);
            if (var.new_porosity_at_vertex) fields.add(var.new_porosity_at_vertex->data(),var.nelem,NODES_PER_ELEM,true);
            fields.add(var.stressyy);
        }
        return fields;
    }

    // Correct each rank's surface elements for their growth by the surface move and share the
    // corrected element fields with the ghost rows. Without finite-density water, the volumes
    // go back to those the caller saved before the move. Finite-density water keeps the moved
    // volumes, which the surface exchange reads.
    void correct_surface() {
        Variables& var = local;
        if (var.pore_strain) surface_pores.resize(2*var.ntop_elems);
        correct_boundary_elements(param, var, *var.top_elems, *var.volume, *var.stress, *var.strain, *var.strain_rate,
                                  *var.plstrain, surface_pores.empty() ? nullptr : surface_pores.data());
        if (!var.fixed_stress_buffer) restore_boundary_volumes(var, *var.top_elems, var.ntop_elems, *var.volume);
        else {
            #pragma acc wait
        }
        if (!surface_pores.empty()) restore_surface_porosity(var, surface_pores);
        double* porosity = var.porosity && param.control.surface_process_option != 0
            ? var.porosity->data() : nullptr;
        exchange(MpiEntity::Element, {{var.volume->data(), 1}, {var.plstrain->data(), 1},
            {var.stress->data(), NSTR}, {var.stressyy->data(), 1}, {var.strain->data(), NSTR},
            {var.strain_rate->data(), NSTR}, {porosity, porosity ? 1 : 0},
            {var.pore_strain ? var.pore_strain->data() : nullptr, var.pore_strain ? 1 : 0},
            {var.structural_porosity ? var.structural_porosity->data() : nullptr, var.structural_porosity ? 1 : 0},
            {var.recoverable_dilation ? var.recoverable_dilation->data() : nullptr, var.recoverable_dilation ? 1 : 0},
            {var.plastic_pore_content ? var.plastic_pore_content->data() : nullptr, var.plastic_pore_content ? 1 : 0},
            {var.pending_plastic_pore_content ? var.pending_plastic_pore_content->data() : nullptr,
             var.pending_plastic_pore_content ? 1 : 0}});
    }

    void boundary() {
        if (surface_version == version || root_version == version) return;
        Fields root_node_fields, root_element_fields;
        if (rank == 0) {
            root_node_fields = surface_node_fields(*master);
            root_element_fields = surface_element_fields(*master);
        }
        gather_rows(true, surface_node_fields(local), root_node_fields, true);
        gather_rows(false, surface_element_fields(local), root_element_fields, true);
        surface_version = version;
    }

    // The strip's coordinates, all that the side-wall tops read between mesh checks.
    void surface_coordinates() {
        if (topography_version == version || surface_version == version ||
            geometry_version == version || root_version == version) return;
        gather_strip_coordinates();
        topography_version = version;
    }

    void gather_strip_coordinates() { gather_strip(local.coord, master ? master->coord : nullptr); }

    // One nodal field of the strip; ON_ROOT is null on the other ranks.
    void gather_strip(array_t* on_rank, array_t* on_root) {
        Fields from, to;
        from.add(on_rank);
        if (rank == 0) to.add(on_root);
        gather_rows(true, from, to, true);
    }

    // Whether each top node's owner holds the neighbors that option 1 diffuses it with. In 3D
    // these share its facets; in 2D they are the next top nodes in x order, which a top that
    // folds back over itself can place in elements the owner does not hold. Root only.
    bool ranks_hold_top_neighbors() const {
#ifdef THREED
        return true;
#else
        if (param.control.surface_process_option != 1) return true;
        const int_vec& top = *master->surfinfo.top_nodes;
        int_vec owner(master->nnode, 0);
        for (int r=0; r<size; ++r)
            for (int i=0; i<parts[r].owned_nodes; ++i) owner[parts[r].nodes[i]] = r;
        for (int g=0; g<int(top.size()); ++g) {
            const auto& held = parts[owner[top[g]]].node_local;
            if ((g > 0 && !held.count(top[g-1])) || (g+1 < int(top.size()) && !held.count(top[g+1])))
                return false;
        }
        return true;
#endif
    }

    // Surface option 1 runs on the ranks between mesh checks: each indexes the top facets and
    // nodes of its compact mesh, as create_surface_info() does the whole mesh's.
    void index_local_surface() {
        Variables& var = local;
        SurfaceInfo& surf = var.surfinfo;
        surf.etop = var.bfacets[iboundz1]->size();
        create_surface_connectivity(var);
        renew(surf.top_facet_elems, surf.etop, 0);
        renew(surf.elem_and_nodes, surf.etop);
        renew(surf.total_dx, var.nnode, 0.);
        renew(surf.total_slope, var.nnode, 0.);
        index_surface(var, surf);
        surf.surf_diff = param.control.surface_diffusivity;
        surf.base_level = param.control.surf_base_level;
        surf.diff_ratio_terrig = param.control.surf_diff_ratio_terrig;
        surf.diff_ratio_marine = param.control.surf_diff_ratio_marine;
#ifdef THREED
        const int nsurf = surf.etop;
#else
        const int nsurf = std::max(surf.ntop - 1, 0);
#endif
        surface_etmp.resize(nsurf);
        surface_terms.resize(nsurf, false);
    }

    // A rank sees only part of a ghost top node's facets: ghosts take this step's dh from their owners.
    void share_surface_dh() {
        Variables& var = local;
#ifndef ACC
        #pragma omp parallel for default(none) shared(var)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i=0; i<var.surfinfo.ntop; ++i)
            (*var.ntmp)[(*var.surfinfo.top_nodes)[i]] = (*var.surfinfo.dh)[i];
        #pragma acc wait
        exchange(MpiEntity::Node, {{var.ntmp->data(), 1}});
#ifndef ACC
        #pragma omp parallel for default(none) shared(var)
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector async
        for (int i=0; i<var.surfinfo.ntop; ++i)
            (*var.surfinfo.dh)[i] = (*var.ntmp)[(*var.surfinfo.top_nodes)[i]];
    }

    // Onto root, the surface accumulators SurfaceTopography leaves on the ranks: dhacc and this
    // step's dh of the owned top nodes, and edvacc_surf of the top facets of owned elements.
    void collect_surface() {
        #pragma acc wait
        Variables& var = local;
        const SurfaceInfo& surf = var.surfinfo;
        std::fill(var.ntmp->begin(), var.ntmp->end(), 0.0);
        for (int i=0; i<surf.ntop; ++i)
            (*var.ntmp)[(*surf.top_nodes)[i]] = (*surf.dh)[i];
        // edvacc_surf by element, one column per facet, in the column layout Fields carry
        double_vec facets(std::size_t(var.nelem) * FACETS_PER_ELEM, 0.0);
        for (int i=0; i<surf.etop; ++i) {
            const auto& facet = (*var.bfacets[iboundz1])[i];
            facets[std::size_t(facet.second) * var.nelem + facet.first] = (*surf.edvacc_surf)[i];
        }
        Fields local_nodes, root_nodes, local_elements, root_elements;
        local_nodes.add(surf.dhacc);
        local_nodes.add(var.ntmp);
        local_elements.add(facets.data(), var.nelem, FACETS_PER_ELEM);
        double_vec root_dh, root_facets;
        if (rank == 0) {
            root_dh.assign(master->nnode, 0.0);
            root_facets.assign(std::size_t(master->nelem) * FACETS_PER_ELEM, 0.0);
            root_nodes.add(master->surfinfo.dhacc);
            root_nodes.add(&root_dh);
            root_elements.add(root_facets.data(), master->nelem, FACETS_PER_ELEM);
        }
        gather_rows(true, local_nodes, root_nodes, true);
        gather_rows(false, local_elements, root_elements, true);
        if (rank == 0) {
            SurfaceInfo& global = master->surfinfo;
            for (int g=0; g<global.ntop; ++g)
                (*global.dh)[g] = root_dh[(*global.top_nodes)[g]];
            for (std::size_t g=0; g<master->bfacets[iboundz1]->size(); ++g) {
                const auto& facet = (*master->bfacets[iboundz1])[g];
                (*global.edvacc_surf)[g] = root_facets[std::size_t(facet.second) * master->nelem + facet.first];
            }
        }
        surface_on_ranks = false;
    }

    void query() {
        if (root_version == version) return;
        if (rank == 0) {
            MpiState state(bytes, true);
            state.value(queries_n);
            state.value(queries_e);
        }
        std::uint64_t nbytes = bytes.size();
        // Check the size before the header goes out and before workers allocate.
        if (rank == 0) count(nbytes);
        MPI_Bcast(&nbytes, 1, MPI_UINT64_T, 0, MPI_COMM_WORLD);
        const int message = count(nbytes);
        if (rank) bytes.resize(nbytes);
        MPI_Bcast(bytes.data(), message, MPI_BYTE, 0, MPI_COMM_WORLD);
        if (rank) {
            MpiState state(bytes, false);
            state.value(queries_n);
            state.value(queries_e);
            state.finish();
        }
        Fields root_node_fields, root_element_fields;
        if (rank == 0) {
            root_node_fields = node_fields(*master);
            root_element_fields = element_fields(*master);
        }
        gather_rows(true, node_fields(local), root_node_fields, false, &queries_n);
        gather_rows(false, element_fields(local), root_element_fields, false, &queries_e);
    }

    void collect_averages() {
        Fields root_node_fields, root_element_fields, local_node_fields, local_element_fields;
        local_node_fields.add(&average_coord);
        local_element_fields.add(&average_strain);
        local_element_fields.add(&average_stress);
        local_element_fields.add(&average_plastic);
        if (rank == 0) {
            Output& output = *master->output;
            output.time0 = average_time;
            output.coord0.resize(global_n, false);
            output.strain0.resize(global_e, false);
            output.stress_avg.resize(global_e, false);
            output.delta_plstrain_avg.resize(global_e);
            root_node_fields.add(&output.coord0);
            root_element_fields.add(&output.strain0);
            root_element_fields.add(&output.stress_avg);
            root_element_fields.add(&output.delta_plstrain_avg);
        }
        gather_rows(true, local_node_fields, root_node_fields);
        gather_rows(false, local_element_fields, root_element_fields);
    }

    void execute(MpiOp op, double arg) {
        current = op;
        inside = true;
        double started = MPI_Wtime();
        double comm_before = communication_s;
        Variables& var = local;
        AccOffloadScope offload(!management(op));
        switch (op) {
        case MpiOp::State:
            distribute(true);
            break;
        case MpiOp::ShearHeat:
            heat_report = {};
            accumulate_shear_heat(var, heat_report);
            break;
        case MpiOp::PoreStart:
            hydraulic_step.begin(param, var);
            break;
        case MpiOp::Porosity:
            update_porosity(param, var);
            break;
        case MpiOp::SurfaceExchange:
            hydraulic_step.surface_exchange(param,var);
            break;
        case MpiOp::FluidContent:
            initialize_fluid_content(param,var);
            break;
        case MpiOp::FluidStep:
            hydraulic_step.advance(param, var);
            break;
        case MpiOp::Temperature:
            update_temperature(param, var, *var.temperature, *var.tmp_result);
            exchange(MpiEntity::Node, {{var.temperature->data(), 1}});
            break;
        case MpiOp::PorePressure:
            update_pore_pressure(param, var, *var.ppressure, *var.pending_pressure_drop, *var.ntmp, *var.tmp_result,
                                 *var.stress, *var.old_mean_stress);
            exchange(MpiEntity::Node, {{var.ppressure->data(), 1}, {var.pending_pressure_drop->data(), 1}});
            break;
        case MpiOp::StrainRate:
            update_strain_rate(var, *var.strain_rate);
            break;
        case MpiOp::Dvoldt:
            compute_dvoldt(var, *var.ntmp, *var.etmp);
            // Carry the lumped dilation predictor with the strain halo.
            if (hydraulic_dilation_predictor(param,var))
                exchange(MpiEntity::Node, {{var.ntmp->data(), 1}, {var.nodal_pressure_storage->data(), 1}});
            else exchange(MpiEntity::Node, {{var.ntmp->data(), 1}});
            break;
        case MpiOp::Edvoldt:
            compute_edvoldt(var, *var.ntmp, *var.edvoldt);
            break;
        case MpiOp::Stress:
            var.slip_step_increment = arg;
            update_stress(param, var, *var.stress, *var.stressyy, *var.dpressure, *var.viscosity, *var.strain,
                          *var.plstrain, *var.delta_plstrain, *var.strain_rate, *var.ppressure, *var.pending_pressure_drop,
                          *var.vel, *var.dyn_fric_coeff, *var.state_variable);
            break;
        case MpiOp::Nmd:
            NMD_stress(var, *var.stress, *var.ntmp, *var.etmp, arg != 0 ? var.stressyy : nullptr);
            break;
        case MpiOp::Force:
            update_force(param, var, *var.force, *var.force_residual, *var.tmp_result);
            break;
        case MpiOp::Velocity:
            update_velocity(var, *var.vel);
            exchange(MpiEntity::Node, {{var.vel->data(), NDIMS}});
            break;
        case MpiOp::VelocityBC:
            apply_vbcs(param, var, *var.vel);
            exchange(MpiEntity::Node, {{var.vel->data(), NDIMS}});
            break;
        case MpiOp::Coordinate:
            update_coordinate(var, *var.coord);
            exchange(MpiEntity::Node, {{var.coord->data(), NDIMS}});
            break;
        case MpiOp::Rotation:
            rotate_stress(var, *var.stress, *var.strain, arg);
            break;
        case MpiOp::Volume:
            update_element_volumes(var);
            exchange(MpiEntity::Element, {{var.volume->data(), 1}});
            break;
        case MpiOp::Mass:
        case MpiOp::MassFixedHydraulics: {
            const bool hydraulic = op == MpiOp::Mass && param.control.has_hydraulic_diffusion;
            compute_mass(param, var, arg, *var.volume_n, *var.mass, *var.tmass, *var.nodal_pressure_storage, *var.ymass,
                         *var.tmp_result, hydraulic);
            exchange(MpiEntity::Node, {{var.volume_n->data(), 1}, {var.mass->data(), 1}, {var.tmass->data(), 1},
                                       {var.ymass->data(), 1}, {var.nodal_pressure_storage->data(), hydraulic ? 1 : 0}});
            break;
        }
        case MpiOp::OldMeanStress:
            update_old_mean_stress(param, var, *var.stress, *var.old_mean_stress);
            break;
        case MpiOp::TimeStep:
            scalar = compute_dt(param, var, arg ? &hydraulic_step : nullptr);
            if (rank == 0) {
                master->max_global_vel_mag = var.max_global_vel_mag;
                master->global_dt_min = var.global_dt_min;
            }
            break;
        case MpiOp::Residual:
            scalar = calculate_residual_force(var, *var.force_residual);
            if (rank == 0) master->l2_residual = scalar;
            break;
        case MpiOp::PhysicalPT:
        case MpiOp::InitialPT:
            var.slip_step_increment = arg;
            pt = op == MpiOp::InitialPT ? run_initial_equilibrium_pt(param, var) :
                                          run_physical_step_pt(param, var, &hydraulic_step);
            if (rank == 0) {
                master->l2_residual = var.l2_residual;
                master->PT_initial_residual_max = var.PT_initial_residual_max;
                master->PT_skip_scale_update = var.PT_skip_scale_update;
                master->PT_force_residual_valid = var.PT_force_residual_valid;
            }
            break;
        case MpiOp::SurfaceTopography:
            if (!var.fixed_stress_buffer)
                save_boundary_volumes(var, *var.top_elems, var.ntop_elems, *var.volume_old);
            if (surface_on_root) {
                // Root moves the top nodes on its mesh and returns the strip's coordinates.
                surface_coordinates();
                if (arg != 0) gather_strip(local.vel, master ? master->vel : nullptr);
                Fields root_coord, local_coord;
                local_coord.add(local.coord);
                if (rank == 0) {
                    root_coord.add(master->coord);
                    AccOffloadScope host(false);
                    const double dh_time = compute_surface_dh(param, *master);
                    correct_boundary_nodes(*master, *master->coord);
                    update_max_surface_speed(param, *master, dh_time, master->surfinfo);
                }
                scatter_rows(true, true, root_coord, local_coord);
            } else {
                // Each rank moves its own top nodes, ghosts by their owners' dh, and keeps the
                // accumulators until root collects them. A rank with no top facet (3D) or segment
                // (2D) holds only ghost top nodes and has nothing to diffuse over.
                if (!surface_etmp.empty()) {
                    double_vec* etmp = var.etmp;
                    elem_cache* terms = var.tmp_result;
                    var.etmp = &surface_etmp;
                    var.tmp_result = &surface_terms;
                    compute_surface_dh(param, var);
                    #pragma acc wait
                    var.etmp = etmp;
                    var.tmp_result = terms;
                }
                share_surface_dh();
                correct_boundary_nodes(var, *var.coord);
                update_max_surface_speed(param, var, var.dt, var.surfinfo);
                allreduce(&var.surfinfo.max_surf_vel, 1, MPI_DOUBLE, MPI_MAX, reduced);
                if (rank == 0) master->surfinfo.max_surf_vel = var.surfinfo.max_surf_vel;
                surface_on_ranks = true;
                // update_mesh() reads the restored side walls' new tops on root's mesh.
                if (param.mesh.remeshing_option == 13) gather_strip_coordinates();
            }
            correct_surface();
            break;
        case MpiOp::Surface: {
            // Between mesh checks, diffusion and deposition touch only the top strip.
            const bool surface_fractions = var.material_fractions && param.control.surface_process_option == 1 &&
                !whole_surface_step(param, var);
            bool whole = var.steps % param.mesh.quality_check_step_interval == 0 ||
                (param.control.surface_process_option != 0 && !surface_fractions);
            if (whole) full();
            else boundary();
            if (rank == 0) {
                const bool mix = master->pore_strain && param.control.surface_process_option != 0;
                if (mix) surface_pores.resize(2*master->ntop_elems);
                surface_processes(param, *master, *master->coord, *master->stress, *master->strain,
                                  *master->strain_rate, *master->plstrain, *master->volume,
                                  master->surfinfo, master->markersets, *master->elemmarkers,
                                  *master->markers_in_elem, mix ? surface_pores.data() : nullptr);
                if (surface_fractions || mix) {
                    refresh_materials(*master, master->material_fractions ? master->top_elems : nullptr);
                }
                if (mix) restore_surface_porosity(*master, surface_pores);
            }
            if (whole) distribute(false);
            else {
                Fields root_node_fields, root_element_fields;
                if (rank == 0) {
                    root_node_fields = surface_node_fields(*master);
                    root_element_fields = surface_element_fields(*master);
                }
                scatter_rows(true, true, root_node_fields, surface_node_fields(var));
                scatter_rows(false, true, root_element_fields, surface_element_fields(var));
                if (surface_fractions) {
                    scatter_material_fractions(true);
                    // Owned nodes also use the newly deposited fractions on ghost cells.
                    var.mat->refresh_elem_cache(&part.surface_elements);
                    refresh_hydraulic_flags();
                }
            }
            break;
        }
        case MpiOp::Remesh:
            full();
            if (rank == 0) remesh(param, *master, int(arg));
            distribute(true);
            break;
        case MpiOp::PhaseChange:
            // The rules change marker materials and, with them, any material volume
            // fractions; every other field on the ranks stays current.
            phase_inputs();
            if (rank == 0) phase_changes(param, *master);
            // scatter_elemmarkers() refreshes the ranks' property caches from both.
            if (local.material_fractions) scatter_material_fractions();
            scatter_elemmarkers();
            refresh_hydraulic_flags();
            break;
        case MpiOp::PrescribedSlip: {
            const bool build = arg != 0;
            if (build) geometry();
            if (rank == 0) update_prescribed_slip_band(param, *master, build);
            if (build) {
                // Band construction reads the current geometry and root's material cache.
                var.slip_eigenstrain = new tensor_t(var.nelem);
                Fields root_band, local_band;
                if (rank == 0) root_band.add(master->slip_eigenstrain);
                local_band.add(var.slip_eigenstrain);
                scatter_rows(false, false, root_band, local_band);
#ifdef ACC
                prefetch_managed(var.slip_eigenstrain->data(), std::size_t(var.nelem) * NSTR * sizeof(double));
                mpi_cuda_check(cudaDeviceSynchronize());
#endif
            } else {
                delete var.slip_eigenstrain;
                var.slip_eigenstrain = nullptr;
            }
            if (root_version == version) root_version = version + 1;
            break;
        }
        case MpiOp::Collect:
            full();
            if (arg != 0) collect_averages();
            break;
        case MpiOp::Geometry:
            geometry();
            break;
        case MpiOp::Boundary:
            if (arg != 0) surface_coordinates();
            else boundary();
            break;
        case MpiOp::Sample:
            query();
            break;
        case MpiOp::Average:
            Output::average_fields(var, param.mesh.quality_check_step_interval,
                                   average_time, average_coord, average_strain, average_stress, average_plastic);
            break;
        case MpiOp::Metrics:
            compute_earthquake_metrics(var, measurements[0], measurements[1]);
            break;
        case MpiOp::Report: {
            // This object is heap memory, which a GPU build manages; MPI gets stack copies.
            std::uint64_t mine = payload_bytes, all = 0;
            MPI_Reduce(&mine, &all, 1, MPI_UINT64_T, MPI_SUM, 0, MPI_COMM_WORLD);
            all_payload_bytes = all;
            double sample[3*int(MpiOp::Count)];
            for (int i=0; i<int(MpiOp::Count); ++i) {
                sample[3*i] = double(calls[i]);
                sample[3*i+1] = elapsed[i];
                sample[3*i+2] = operation_comm[i];
            }
            if (rank == 0) rank_profile.resize(size*3*int(MpiOp::Count));
            MPI_Gather(sample, 3*int(MpiOp::Count), MPI_DOUBLE, rank_profile.data(), 3*int(MpiOp::Count),
                       MPI_DOUBLE, 0, MPI_COMM_WORLD);
            break;
        }
        default:
            die(EXIT_INTERNAL_ASSERT, "unknown MPI operation");
        }
        // Every command boundary permits host-side scalar/cache changes, output
        // or state redistribution. No outstanding GPU producer may cross it.
        #pragma acc wait
        // Scalar diagnostics do not invalidate current copies of field arrays.
        switch (op) {
        case MpiOp::Collect:
        case MpiOp::Geometry:
        case MpiOp::Boundary:
        case MpiOp::Sample:
        case MpiOp::Average:
        case MpiOp::Metrics:
        case MpiOp::TimeStep:
        case MpiOp::Residual:
        case MpiOp::Report:
            break;
        default:
            ++version;
        }
        ++calls[int(op)];
        elapsed[int(op)] += MPI_Wtime() - started;
        operation_comm[int(op)] += communication_s - comm_before;
        inside = false;
    }

    void pack_transfer(Buffers& buffer, MpiPeerBuffer& transfer, int destination, const Fields& fields,
                       const int_vec& sending, const int_vec& receiving) {
        const int ns = count(sending.size()*fields.columns);
        const int nr = count(receiving.size()*fields.columns);
#ifdef ACC
        buffer.gpu_recv.resize(nr);
        pack_device(fields,sending,buffer.gpu_send);
        transfer = {destination,buffer.gpu_send.host(),buffer.gpu_recv.host(),ns,nr};
#else
        buffer.recv.resize(nr);
        pack(fields,sending,buffer.send);
        transfer = {destination,buffer.send.data(),buffer.recv.data(),ns,nr};
#endif
        payload_bytes += std::uint64_t(ns)*sizeof(double);
    }

    void begin_exchange(MpiEntity entity, std::initializer_list<std::pair<double*,int>> arrays,
                        bool subset = false, double* mask = nullptr) {
        if (pending_active) die(EXIT_INTERNAL_ASSERT, "overlapping halo buffers reused before completion");
        const bool nodes = entity == MpiEntity::Node;
        Fields fields;
        if (mask) fields.add(mask,local.nnode,1);
        for (auto array : arrays) fields.add(array.first, nodes ? local.nnode : local.nelem, array.second);
        #pragma acc wait
        double start = MPI_Wtime();
        for (std::size_t i = 0; i < peer.size(); ++i) {
            const auto& halo = part.halos[i];
            auto& b = peer[i];
            pack_transfer(b,transfers[i],halo.rank,fields,
                          subset ? b.active_send : nodes ? halo.send_nodes : halo.send_elements,
                          subset ? b.active_recv : nodes ? halo.recv_nodes : halo.recv_elements);
        }
        pending = mpi_post_buffers(transfers.data(),peer.size(),nodes ? 30 : 31,requests.data());
        pending_subset = subset;
        pending_nodes = nodes;
        pending_fields = fields;
        pending_active = true;
        communication_s += MPI_Wtime() - start;
    }

    void finish_exchange() {
        if (!pending_active) die(EXIT_INTERNAL_ASSERT, "halo completion without a posted exchange");
        const double started = MPI_Wtime();
        mpi_finish_buffers(pending, requests.data());
        for (std::size_t i = 0; i < peer.size(); ++i) {
            const auto& rows = pending_subset ? peer[i].active_recv :
                               pending_nodes ? part.halos[i].recv_nodes : part.halos[i].recv_elements;
#ifdef ACC
            unpack_device(pending_fields, rows, peer[i].gpu_recv);
#else
            unpack(pending_fields, rows.data(), rows.size(), peer[i].recv.data());
#endif
        }
        communication_s += MPI_Wtime() - started;
        pending_active = false;
    }

    void exchange(MpiEntity entity, std::initializer_list<std::pair<double*,int>> arrays) {
        begin_exchange(entity, arrays);
        finish_exchange();
    }

    // In place through a host vector: a caller may pass a managed vector (see mpi_host_vector).
    template<class T> void allreduce(T* data, int count, MPI_Datatype type, MPI_Op op, mpi_host_vector<T>& buffer) {
        buffer.assign(data, data + count);
        const double start = MPI_Wtime();
        MPI_Allreduce(MPI_IN_PLACE, buffer.data(), count, type, op, MPI_COMM_WORLD);
        communication_s += MPI_Wtime() - start;
        std::copy(buffer.begin(), buffer.end(), data);
    }
};

// The manifest's [runtime.mpi]: where the ranks run and how many threads each
// uses. Collective; only the root's copy is filled.
static std::vector<std::pair<std::string, std::string>>
runtime_summary(int rank, int size, int provided, int local_rank, int local_size)
{
    int threads = omp_team_size_now();
    if (threads < 1) threads = 1;   // a build without OpenMP
    const int mine[2] = {local_size, threads};
    int low[2], high[2], nodes = 0;
    const int leader = local_rank == 0;
    MPI_Reduce(mine, low, 2, MPI_INT, MPI_MIN, 0, MPI_COMM_WORLD);
    MPI_Reduce(mine, high, 2, MPI_INT, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&leader, &nodes, 1, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);
    if (rank != 0) return {};

    auto range = [](int a, int b) {
        return a == b ? std::to_string(a) : std::to_string(a) + "-" + std::to_string(b);
    };
    const char* level = provided == MPI_THREAD_MULTIPLE ? "multiple"
                      : provided == MPI_THREAD_SERIALIZED ? "serialized" : "funneled";
    // The version string's first clause, e.g. "Open MPI v4.1.6" or "MPICH Version: 4.0".
    char version[MPI_MAX_LIBRARY_VERSION_STRING] = {};
    int length = 0;
    MPI_Get_library_version(version, &length);
    std::string raw(version), library;
    raw = raw.substr(0, raw.find_first_of(",\n"));
    for (char c : raw) {
        if (!std::isspace(static_cast<unsigned char>(c))) library += c;
        else if (!library.empty() && library.back() != ' ') library += ' ';
    }
    while (!library.empty() && library.back() == ' ') library.pop_back();

    return {{"ranks", std::to_string(size)},
            {"nodes", std::to_string(nodes)},
            {"ranks_per_node", range(low[0], high[0])},
            {"threads_per_rank", range(low[1], high[1])},
            {"thread_level", level},
            {"library", library.empty() ? "unknown" : library}};
}

// Built before main's try block, so it ends its own failures as worker_loop() does.
MpiSimulation::MpiSimulation(Param& param) try : impl_(new Impl(param)) {
    int provided;
    MPI_Init_thread(nullptr, nullptr, MPI_THREAD_FUNNELED, &provided);
    if (provided < MPI_THREAD_FUNNELED) die(EXIT_RUNTIME_RESOURCE, "MPI_THREAD_FUNNELED required");
    MPI_Comm_rank(MPI_COMM_WORLD, &impl_->rank);
    MPI_Comm_size(MPI_COMM_WORLD, &impl_->size);
    MPI_Comm local;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, impl_->rank, MPI_INFO_NULL, &local);
    int local_rank, local_size;
    MPI_Comm_rank(local, &local_rank);
    MPI_Comm_size(local, &local_size);
#ifdef ACC
    if (selected_device != local_rank) die(EXIT_CONFIG_VALUE, "GPU device selection differs from MPI's local rank");
    int current = -1;
    mpi_cuda_check(cudaGetDevice(&current));
    if (current != selected_device) die(EXIT_INTERNAL_ASSERT, "CUDA/OpenACC device selection differs");
    cudaDeviceProp device{};
    mpi_cuda_check(cudaGetDeviceProperties(&device, current));
    mpi_host_vector<char> uuids(16*local_size);
    MPI_Allgather(device.uuid.bytes, 16, MPI_BYTE, uuids.data(), 16, MPI_BYTE, local);
    for (int i=0; i<local_size; ++i) {
        for (int j=i+1; j<local_size; ++j) {
            if (std::memcmp(uuids.data() + 16*i, uuids.data() + 16*j, 16) == 0)
                die(EXIT_CONFIG_VALUE, "GPU MPI ranks selected the same physical GPU");
        }
    }
    char hostname[MPI_MAX_PROCESSOR_NAME];
    int length;
    MPI_Get_processor_name(hostname, &length);
    const char* hex = "0123456789abcdef";
    char uuid[33] = {};
    for (int i=0; i<16; ++i) {
        unsigned char byte = static_cast<unsigned char>(device.uuid.bytes[i]);
        uuid[2*i] = hex[byte >> 4];
        uuid[2*i+1] = hex[byte & 15];
    }
    std::ostringstream identity;
    identity << "[mpi][device] rank=" << impl_->rank << " host=" << hostname
             << " local_rank=" << local_rank << " device=" << current << " uuid=" << uuid
             << " fields=managed halo_transport=host_staged\n";
    std::cout << identity.str() << std::flush;
#endif
    MPI_Comm_free(&local);
    impl_->runtime = runtime_summary(impl_->rank, impl_->size, provided, local_rank, local_size);
    impl_->local.mpi = this;
    if (is_root())
        std::cout << "[mpi] compact spatial partitions; ranks=" << impl_->size
                  << "; neighbor halos; centralized mesh management\n";
}
catch (const std::bad_alloc&) {
    die(EXIT_RUNTIME_RESOURCE, "MPI startup allocation failed");
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    die(EXIT_INTERNAL_UNREACHABLE, "MPI startup exception");
}

MpiSimulation::~MpiSimulation() {
    if (is_root()) {
        Command stop{};
        stop.operation = int(MpiOp::Stop);
        MPI_Bcast(&stop, sizeof(stop), MPI_BYTE, 0, MPI_COMM_WORLD);
    }
    MPI_Finalize();
}

const std::vector<std::pair<std::string, std::string>>& MpiSimulation::runtime_fields() const {
    return impl_->runtime;
}

std::string MpiSimulation::share_text(const std::string& text) const {
    unsigned long long size = text.size();
    MPI_Bcast(&size, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
    std::string shared = is_root() ? text : std::string(size, '\0');
    MPI_Bcast(&shared[0], int(size), MPI_CHAR, 0, MPI_COMM_WORLD);
    return shared;
}

bool MpiSimulation::is_root() const {
    return impl_->rank == 0;
}

bool MpiSimulation::distributed() const {
    if (!impl_->active) return false;
#ifdef ACC
    return true; // A single GPU exercises the same compact backend without halos.
#else
    return impl_->size > 1;
#endif
}

bool MpiSimulation::in_kernel() const {
    return impl_->inside && !management(impl_->current);
}

int MpiSimulation::owned_nodes() const {
    return impl_->part.owned_nodes;
}

int MpiSimulation::owned_elements() const {
    return impl_->part.owned_elements;
}

int MpiSimulation::global_element(int element) const {
    return impl_->part.elements[element];
}

int MpiSimulation::local_element(int global) const {
    // Owned rows, then ghost rows, each in global order.
    const int_vec& rows = impl_->part.elements;
    const auto owned = rows.begin() + impl_->part.owned_elements;
    for (auto range : {std::make_pair(rows.begin(), owned), std::make_pair(owned, rows.end())}) {
        const auto at = std::lower_bound(range.first, range.second, global);
        if (at != range.second && *at == global) return int(at - rows.begin());
    }
    return -1;
}

int MpiSimulation::global_nodes() const {
    return impl_->global_n;
}

double MpiSimulation::result() const {
    return impl_->scalar;
}

ShearHeatReport MpiSimulation::shear_heat_report() const {
    return impl_->heat_report;
}

PTResult MpiSimulation::pt_result() const {
    return impl_->pt;
}

void MpiSimulation::attach(Variables& var) {
    impl_->master = &var;
    impl_->active = true;
    synchronize(var);
}

void MpiSimulation::synchronize(Variables& var) {
    dispatch(MpiOp::State, var);
}

bool MpiSimulation::dispatch(MpiOp op, const Variables& var, double arg) {
    auto& impl = *impl_;
    if (!distributed() || impl.inside || impl.master != &var) return false;
    // Keep marker maintenance and requested surface reports on root. On other
    // steps option 1 moves the top nodes on the ranks, or on root when a 2D
    // partition leaves a top node's owner without its neighbors in x, and option
    // 11 moves them on root, which reaches GoSPL. The ranks correct their own
    // surface elements. With material volume fractions
    // root mixes the deposited material in the surface strip.
    if (op == MpiOp::Surface && !whole_surface_step(impl.param, var)) {
        bool idle = impl.param.control.surface_process_option == 0;
        if (idle) {
            std::fill(impl.master->surfinfo.dh->begin(), impl.master->surfinfo.dh->end(), 0.0);
            impl.master->surfinfo.max_surf_vel = 0;
            // No top node moves and no marker update runs: surface_processes() would change
            // nothing on the ranks, and the next command gives them the zero surface speed.
            return true;
        }
#ifdef HAS_GOSPL_CPP_INTERFACE
        // Between two couplings GoSPL only counts the time. Its surface speed holds until the next one.
        // Finite-density flow exchanges water at the surface in every step, so it goes on below.
        GoSPLCoupling* coupling = impl.master->gospl_coupling;
        if (coupling && !impl.param.control.has_hydraulic_diffusion) {
            const double years = coupling->years + var.dt / YEAR2SEC;
            if (!impl.master->gospl_driver->coupling_due(coupling->steps + 1, years)) {
                coupling->years = years;
                ++coupling->steps;
                return true;
            }
        }
#endif
        const int option = impl.param.control.surface_process_option;
        if ((option == 1 || option == 11) && !impl.master->material_fractions) {
            // Root keeps the material volume fractions, so with them deposition
            // mixes the surface cells there every step.
            op = MpiOp::SurfaceTopography;
#ifdef HAS_GOSPL_CPP_INTERFACE
            if (option == 11) arg = gospl_reads_velocity(var);
#endif
        }
    }
    Command command{};
    command.operation = int(op);
    command.steps = var.steps;
    command.time = var.time;
    command.dt = var.dt;
    command.motion_dt = var.motion_dt;
    command.max_vbc = var.max_vbc_val;
    command.max_vel = var.max_global_vel_mag;
    command.global_dt = var.global_dt_min;
    command.surface_vel = var.surfinfo.max_surf_vel;
    command.argument = arg;
    command.hydraulic = impl.param.control.has_hydraulic_diffusion;
    command.body_adjustment = impl.param.ic.has_body_force_adjustment;
    MPI_Bcast(&command, sizeof(command), MPI_BYTE, 0, MPI_COMM_WORLD);
    impl.command(command);
    impl.execute(op, arg);
    return true;
}

int MpiSimulation::worker_loop() try {
    // Rank zero alone answers the signals that stop a run (catch_stop_signals()), and its Stop
    // ends this loop. A launcher can send them to every rank.
    for (const StopSignal& s : stop_signals) std::signal(s.number, SIG_IGN);
    for (;;) {
        Command command{};
        MPI_Bcast(&command, sizeof(command), MPI_BYTE, 0, MPI_COMM_WORLD);
        if (MpiOp(command.operation) == MpiOp::Stop) return 0;
        impl_->command(command);
        impl_->execute(MpiOp(command.operation), command.argument);
    }
}
catch (const std::bad_alloc&) {
    die(EXIT_RUNTIME_RESOURCE, "MPI worker allocation failed");
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    die(EXIT_INTERNAL_UNREACHABLE, "MPI worker exception");
}

void MpiSimulation::exchange(MpiEntity entity, std::initializer_list<std::pair<double*,int>> arrays) {
    impl_->exchange(entity, arrays);
}

void MpiSimulation::begin_exchange(MpiEntity entity, std::initializer_list<std::pair<double*,int>> arrays) {
    impl_->begin_exchange(entity, arrays);
}

void MpiSimulation::exchange_active(std::initializer_list<std::pair<double*,int>> arrays, double* mask) {
    impl_->begin_exchange(MpiEntity::Node, arrays, !mask, mask);
    impl_->finish_exchange();
    if (!mask) return;
    // Use the owner flags already staged for MPI. A ghost does not have
    // its full support and cannot decide its own clock independently.
    auto select = [](const int_vec& rows, const double* flags, int_vec& active) {
        active.clear();
        active.reserve(rows.size());
        for (std::size_t j=0; j<rows.size(); ++j)
            if (flags[j]) active.push_back(rows[j]);
    };
    for (std::size_t i=0; i<impl_->part.halos.size(); ++i) {
        const auto& halo = impl_->part.halos[i];
        auto& peer = impl_->peer[i];
        select(halo.send_nodes, impl_->transfers[i].send, peer.active_send);
        select(halo.recv_nodes, impl_->transfers[i].receive, peer.active_recv);
    }
}

void MpiSimulation::finish_exchange() {
    impl_->finish_exchange();
}

// Build a sparse overlap once per frozen pressure operator. Only requests
// and their stencil rows travel during setup, never a global matrix.
int_vec MpiSimulation::column_ends(int end) {
    auto& impl = *impl_;
    mpi_host_vector<int> ends(impl.size);
    const double start = MPI_Wtime();
    MPI_Allgather(&end, 1, MPI_INT, ends.data(), 1, MPI_INT, MPI_COMM_WORLD);
    impl.communication_s += MPI_Wtime()-start;
    return int_vec(ends.begin(),ends.end());
}

void MpiSimulation::route(std::vector<double_vec>& messages) {
    auto& impl = *impl_;
    const int ranks = impl.size;
    auto& layout = impl.layout;
    layout.resize(4*std::size_t(ranks));
    int *out = layout.data(), *in = out+ranks, *from = in+ranks, *to = from+ranks;
    std::size_t total = 0;
    for (int i = 0; i < ranks; ++i) {
        out[i] = count(messages[i].size());
        from[i] = count(total);
        total += messages[i].size();
    }
    // Size the pinned staging area once before copying the sparse rows.
    impl.send.resize(total);
    for (int i = 0; i < ranks; ++i)
        std::copy(messages[i].begin(),messages[i].end(),impl.send.begin()+from[i]);
    const double start = MPI_Wtime();
    MPI_Alltoall(out,1,MPI_INT,in,1,MPI_INT,MPI_COMM_WORLD);
    std::size_t size = 0;
    for (int i = 0; i < ranks; ++i) {
        to[i] = count(size);
        size += in[i];
    }
    impl.recv.resize(size);
    MPI_Alltoallv(impl.send.data(),out,from,MPI_DOUBLE,impl.recv.data(),in,to,MPI_DOUBLE,MPI_COMM_WORLD);
    impl.communication_s += MPI_Wtime()-start;
    impl.payload_bytes += impl.send.size()*sizeof(double);
    for (int i = 0; i < ranks; ++i)
        messages[i].assign(impl.recv.begin()+to[i],impl.recv.begin()+to[i]+in[i]);
}

void MpiSimulation::stencil_plan(std::vector<MpiStencilRows> send, std::vector<MpiStencilRows> recv) {
    auto& impl = *impl_;
    std::size_t n = 0;
    for (int i = 0; i < impl.size; ++i) {
        if (send[i].ids.empty() && recv[i].ids.empty()) continue;
        if (n == impl.stencil.size()) impl.stencil.emplace_back();
        auto& peer = impl.stencil[n++];
        peer.rank = i;
        peer.sending = std::move(send[i]);
        peer.receiving = std::move(recv[i]);
    }
    impl.stencil.resize(n);
    if (n > impl.transfers.size()) {
        impl.transfers.resize(n);
        impl.requests.resize(2*n);
    }
}

// Only the current term enters the sparse product. The previous term
// enters pointwise, so it needs one less layer. Pack both in one pass.
template<bool Pack>
static void stencil_values(const int* ids, int split, int size, double* current, double* previous, double* data) {
    if (!size) return;
    #pragma acc parallel loop deviceptr(ids,current,previous,data)
    for (int i = 0; i < size; ++i) {
        double* field = i < split ? current : previous;
        const int n = ids[i < split ? i : i-split];
        if (Pack) data[i] = field[n];
        else field[n] = data[i];
    }
}

void MpiSimulation::exchange_stencil(int depth, double* current, double* previous) {
    auto& impl = *impl_;
    if (impl.pending_active) die(EXIT_INTERNAL_ASSERT, "stencil overlaps a pending halo exchange");
    const auto size = [&](const MpiStencilRows& rows) {
        return count(rows.end[depth]+(previous ? rows.end[depth-1] : 0));
    };
    #pragma acc wait
    const double start = MPI_Wtime();
    for (std::size_t i = 0; i < impl.stencil.size(); ++i) {
        auto& b = impl.stencil[i];
        const int ns = size(b.sending), nr = size(b.receiving);
        b.send.resize(ns);
        b.recv.resize(nr);
#ifdef ACC
        auto* data = b.send.device();
        impl.transfers[i] = {b.rank,b.send.host(),b.recv.host(),ns,nr};
#else
        auto* data = b.send.data();
        impl.transfers[i] = {b.rank,data,b.recv.data(),ns,nr};
#endif
        stencil_values<true>(b.sending.ids.data(),b.sending.end[depth],ns,current,previous,data);
#ifdef ACC
        b.send.download();
#endif
        impl.payload_bytes += std::uint64_t(ns)*sizeof(double);
    }
    const int pending = mpi_post_buffers(impl.transfers.data(),impl.stencil.size(),30,impl.requests.data());
    mpi_finish_buffers(pending,impl.requests.data());
    for (std::size_t i = 0; i < impl.stencil.size(); ++i) {
        auto& b = impl.stencil[i];
#ifdef ACC
        b.recv.upload();
        auto* data = b.recv.device();
#else
        auto* data = b.recv.data();
#endif
        stencil_values<false>(b.receiving.ids.data(),b.receiving.end[depth],b.recv.size(),current,previous,data);
    }
    impl.communication_s += MPI_Wtime()-start;
}

std::pair<double,double> MpiSimulation::clock_and_communication() const {
    return {MPI_Wtime(),impl_->communication_s};
}

MpiNodeRows MpiSimulation::gather_rows(int pass) const {
    const auto& rows = pass == 0 ? impl_->part.interior_nodes : impl_->part.interface_nodes;
    return {rows.data(), int(rows.size())};
}

void MpiSimulation::collect(const Variables& var, bool averages) {
    dispatch(MpiOp::Collect, var, averages ? 1 : 0);
}

void MpiSimulation::geometry(const Variables& var) {
    dispatch(MpiOp::Geometry, var);
}

void MpiSimulation::boundary(const Variables& var) {
    // Between mesh checks, option 1 reads only the strip's coordinates.
    const bool coordinates = impl_->param.control.surface_process_option == 1 &&
        !whole_surface_step(impl_->param, var);
    dispatch(MpiOp::Boundary, var, coordinates ? 1 : 0);
}

void MpiSimulation::sample(const Variables& var, const int_vec& nodes, const int_vec& elements) {
    impl_->queries_n = nodes;
    impl_->queries_e = elements;
    dispatch(MpiOp::Sample, var);
}

bool MpiSimulation::metrics(const Variables& var, double& speed, double& plastic_rate) {
    if (!dispatch(MpiOp::Metrics, var)) return false;
    speed = impl_->measurements[0];
    plastic_rate = impl_->measurements[1];
    return true;
}

void MpiSimulation::minimum(double* data, int count) {
    impl_->allreduce(data, count, MPI_DOUBLE, MPI_MIN, impl_->reduced);
}

double MpiSimulation::maximum(double value) {
    maximum(&value, 1);
    return value;
}

double MpiSimulation::sum(double value) {
    sum(&value, 1);
    return value;
}

void MpiSimulation::sum(double* data, int count) {
    impl_->allreduce(data, count, MPI_DOUBLE, MPI_SUM, impl_->reduced);
}

void MpiSimulation::maximum(double* data, int count) {
    impl_->allreduce(data, count, MPI_DOUBLE, MPI_MAX, impl_->reduced);
}

int MpiSimulation::prefix(int value) {
    int offset = 0;
    const double start = MPI_Wtime();
    MPI_Exscan(&value, &offset, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    impl_->communication_s += MPI_Wtime()-start;
    return is_root() ? 0 : offset;
}

int MpiSimulation::sum(int value) {
    int total;
    double start = MPI_Wtime();
    MPI_Allreduce(&value, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    impl_->communication_s += MPI_Wtime() - start;
    return total;
}

void MpiSimulation::maximum(int* data, int count) {
    impl_->allreduce(data, count, MPI_INT, MPI_MAX, impl_->reduced_int);
}

void MpiSimulation::report() {
    if (impl_->master) dispatch(MpiOp::Report, *impl_->master);
    const auto& impl = *impl_;
    std::cout << std::fixed << std::setprecision(9);
    for (int i=0; i<int(MpiOp::Count); ++i) {
        if (impl.calls[i])
            std::cout << "[mpi][kernel] name=" << op_name(MpiOp(i)) << " calls=" << impl.calls[i]
                      << " seconds=" << impl.elapsed[i] << '\n';
    }
    std::cout << "[mpi][communication] seconds=" << impl.communication_s << " halo_sent_bytes=" << impl.all_payload_bytes
              << " root_collection_bytes=" << impl.root_bytes << " state_bytes=" << impl.state_bytes << '\n';
    const int stride = 3*int(MpiOp::Count);
    for (int r=0; r<impl.size && !impl.rank_profile.empty(); ++r) {
        const double* profile = impl.rank_profile.data() + r*stride;
        for (int i=0; i<int(MpiOp::Count); ++i) {
            if (profile[3*i])
                std::cout << "[mpi][rank-profile] rank=" << r << " operation=" << op_name(MpiOp(i))
                          << " calls=" << profile[3*i]
                          << " elapsed_s=" << profile[3*i+1] << " communication_s=" << profile[3*i+2]
                          << " outside_communication_s=" << std::max(0.0, profile[3*i+1] - profile[3*i+2]) << '\n';
        }
    }
}
#endif
