#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>

#include <zlib.h>

#include "constants.hpp"
#include "parameters.hpp"
#include "binaryio.hpp"
#include "utils.hpp"
#include "markerset.hpp"
#include "runtime_info.hpp"

namespace {

// A frame's provenance as one field list: sink(name, value) takes a
// std::string, an int or a double. The set is fixed, so an unknown value is a sentinel
// ("unknown", -1, 0) that a reader must reject. peak_rss_gib is the caller's running peak.
template <class Sink>
void provenance_fields(Sink& sink, const BuildInfo& build, const CpuInfo& cpu,
                       const DeviceInfo& dev, const std::string& restart_from,
                       double& peak_rss_gib)
{
    const std::string unknown("unknown");
    sink("code_rev", build.rev);
    sink("code_branch", build.branch);
    sink("code_dirty", build.dirty);
    sink("code_origin", build.origin);
    sink("code_state_time", build.state_time);
    sink("build_os", build.build_os);
    sink("builder", build.builder);
    sink("exe_mtime", build.exe_mtime);

    sink("os", cpu.os);
    sink("runner", cpu.runner);
    sink("cpu_model", cpu.model);
    sink("logical_cores", cpu.logical_cores);
    sink("mem_total_gib", cpu.mem_total_gib);
    // Sampled per frame: the PT loop's reduction order, so its results, follow the team size.
    sink("omp_threads", omp_team_size_now());

    sink("kernel", dev.kernel);
    // A filtered 8-GPU node reads gpu_device "0/1": only the filter names the card.
    if (dev.acc_build)
        sink("gpu_visible_devices", dev.visible_devices);
    if (dev.using_gpu) {
        sink("gpu_model", dev.name.empty() ? unknown : dev.name);
        // N/M, the manifest's selected= form, so a grep for either finds both.
        sink("gpu_device", std::to_string(dev.active_dev) + "/" + std::to_string(dev.num_devices));
        sink("gpu_cuda_driver", dev.cuda_driver.empty() ? unknown : dev.cuda_driver);
        sink("gpu_mem_total_gib", dev.mem_total_gib);
        sink("gpu_mem_free_at_start_gib", dev.mem_free_gib);
        sink("gpu_mem_used_dev_gib", device_mem_used_dev_gib(dev));
    }
    // Else a lone frame of a restarted run credits its whole state to this leg.
    sink("restart_from", restart_from);

    // Resource use at this write, so a run's frames form a time series.
    sink("mem_rss_gib", sample_rss_gib(peak_rss_gib));
    sink("mem_peak_rss_gib", peak_rss_gib);
    sink("mem_avail_gib", host_mem_avail_gib_now());
    sink("cpu_time_sec", process_cpu_time_sec());
    sink("load_avg_1m", host_load_avg_1m());
    sink("write_time", local_now());
}

} // anonymous namespace


void rename_to_old_backup(const char *filename) {
    // Use the next number after the highest backup found (.old, .old2, ...).
    // The search stops after 200 consecutive candidates fail to open; fopen on a
    // missing file returns at once, so the probes cost little.
    std::string fpath(filename);
    int max_n = 0;
    for (int n = 1; n <= max_n + 200; ++n) {
        std::string candidate = fpath + ".old" + (n == 1 ? "" : std::to_string(n));
        std::FILE *f = std::fopen(candidate.c_str(), "r");
        if (f) { std::fclose(f); max_n = n; }
    }
    int next_n = max_n + 1;
    std::string backup = fpath + ".old" + (next_n == 1 ? "" : std::to_string(next_n));
    if (std::rename(filename, backup.c_str()) == 0)
        std::cerr << "[Runtime][IO] Renamed '" << filename << "' -> '" << backup
                  << "' (preserving previous output)\n";
}


HDF5Output::HDF5Output(const char *filename, const int hdf5_compression_level,
                       const bool rename_if_exists)
    : file_name(filename), backs_up(rename_if_exists), compression_level(hdf5_compression_level)
{
    hid_t fapl_id = H5Pcreate(H5P_FILE_ACCESS);
    // Locking off (use_file_locking = false) so ParaView can read a frame while the run
    // still holds it; ignore_when_disabled = true tolerates builds that already disabled
    // it. HDF5 then no longer refuses a second writer, so two runs sharing a modelname
    // corrupt the file silently. H5Pset_file_locking needs HDF5 >= 1.10.7.
#if H5_VERSION_GE(1, 10, 7)
    H5Pset_file_locking(fapl_id, false, true);
#endif
    file_id = H5Fcreate(part_name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, fapl_id);
    H5Pclose(fapl_id);

    if (file_id < 0) {
        die_error(EXIT_IO_OPEN, "H5Fcreate failed: ", part_name());
    }

    write_header();
}

// End the run after a failed write of a file or of one array in it, as on a full disk.
[[noreturn]] static void die_writing(const std::string& file, const std::string& array = "")
{
    // The exit handler of HDF5 1.10 closes the failed file again and crashes. This one runs before it.
    std::atexit([] {
        std::cout.flush();
        std::fflush(nullptr);
        std::_Exit(EXIT_IO_RW);
    });
    die_error(EXIT_IO_RW, "Writing ", array.empty() ? "" : "'" + array + "' in ", "'", file, "' failed.");
}

HDF5Output::~HDF5Output()
{
    // Open only if an exception ends the write: the file keeps its .part name.
    if (file_id >= 0) H5Fclose(file_id);
}

void HDF5Output::close()
{
    PROFILE_RANGE(__FUNCTION__);
    if (file_id >= 0) {
        // HDF5 holds data and metadata back until here, so a full disk can show only now.
        const bool flushed = H5Fflush(file_id, H5F_SCOPE_GLOBAL) >= 0;
        if (H5Fclose(file_id) < 0 || !flushed) die_writing(file_name);
        file_id = -1;
    }
}

void HDF5Output::publish()
{
    if (backs_up) rename_to_old_backup(file_name.c_str());
    if (std::rename(part_name().c_str(), file_name.c_str()) != 0)
        die_error(EXIT_IO_RW, "cannot rename '", part_name(), "' to '", file_name, "'.");
}

// Write data to the new dataset at path and close it: HDF5 can hold data back until the close.
void HDF5Output::write_and_close(hid_t dset_id, hid_t type, const void *data, const std::string& path)
{
    if (dset_id < 0 || H5Dwrite(dset_id, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0 || H5Dclose(dset_id) < 0)
        die_writing(file_name, path);
}

// Create a group with link creation order tracking (required by VTKHDF Assembly trees)
hid_t HDF5Output::create_group_with_order(const std::string& path) {
    hid_t gcpl_id = H5Pcreate(H5P_GROUP_CREATE);
    H5Pset_link_creation_order(gcpl_id, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);

    hid_t gid  = H5Gcreate2(file_id, path.c_str(), H5P_DEFAULT, gcpl_id, H5P_DEFAULT);
    H5Pclose(gcpl_id);

    if (gid < 0) {
        die_error(EXIT_IO_RW, "H5Gcreate2 failed for ", path);
    }
    return gid;
}

// Add a soft link named `linkName` under `assemblyNodePath` that points to `targetAbsPath`
void HDF5Output::add_soft_link(const std::string& assemblyNodePath,
                          const std::string& linkName,
                          const std::string& targetAbsPath) {
    hid_t gid = H5Gopen2(file_id, assemblyNodePath.c_str(), H5P_DEFAULT);
    if (gid < 0) {
        die_error(EXIT_IO_RW, "H5Gopen2 failed for ", assemblyNodePath);
    }

    herr_t status = H5Lcreate_soft(targetAbsPath.c_str(),
                                   gid,
                                   linkName.c_str(),
                                   H5P_DEFAULT,
                                   H5P_DEFAULT);
    H5Gclose(gid);
    if (status < 0) {
        die_error(EXIT_IO_RW, "H5Lcreate_soft failed for link '", linkName, "'");
    }
}

void HDF5Output::write_header()
{
    write_attribute(NDIMS, "ndims", file_id);
    write_attribute(FILE_REVISION, "revision", file_id);
    write_attribute(RESTART_REVISION, "restart_revision", file_id);

    hid_t gid = create_group_with_order("/VTKHDF");

    std::string vtkhdf_type = "PartitionedDataSetCollection";
    write_attribute(vtkhdf_type, "Type", gid);

    int_vec version = {2, 1};
    write_attribute(version, "Version", 2, gid);
    H5Gclose(gid);

    gid = create_group_with_order("/VTKHDF/Assembly");
    H5Gclose(gid);
}

namespace {

struct AttrSink {
    HDF5Output& out;
    hid_t& g;
    template <class T> void operator()(const char* name, const T& v) { out.write_attribute(v, name, g); }
};

} // anonymous namespace

// The provenance as attributes of a /provenance group, outside /VTKHDF where it cannot
// collide with the schema.
void HDF5Output::write_run_provenance(const BuildInfo& build, const CpuInfo& cpu,
                                      const DeviceInfo& dev, const std::string& restart_from,
                                      double& peak_rss_gib)
{
    hid_t g = H5Gcreate2(file_id, "/provenance", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (g < 0) return;   // metadata must never abort a run
    AttrSink sink = {*this, g};
    provenance_fields(sink, build, cpu, dev, restart_from, peak_rss_gib);
    H5Gclose(g);
}


// NUL padded. In the object header (compact) while it fits: the limit is 64 KiB less the header,
// 65 531 bytes measured with HDF5 2.0.0; the margin to 64 000 is for other versions (untuned).
void HDF5Output::write_text(const std::string& path, const std::string& text)
{
    const hid_t type = H5Tcopy(H5T_C_S1);
    H5Tset_size(type, text.size());
    H5Tset_strpad(type, H5T_STR_NULLPAD);
    const hid_t space = H5Screate(H5S_SCALAR);
    const hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_layout(dcpl, text.size() < 64000 ? H5D_COMPACT : H5D_CONTIGUOUS);
    const hid_t dset = H5Dcreate2(file_id, path.c_str(), type, space, H5P_DEFAULT, dcpl, H5P_DEFAULT);
    H5Pclose(dcpl);
    write_and_close(dset, type, text.data(), path);
    H5Sclose(space);
    H5Tclose(type);
}


void HDF5Output::write_block_metadata(const Variables& var, const std::string& base, MarkerSet* ms)
{
    int cell_type, link_idx;

    has_metadata = false;
    block_base = base;
    std::string block_path = "/VTKHDF/" + base;

    hid_t gid_block = create_group_with_order(block_path);

    std::string vtkhdf_type = "UnstructuredGrid";
    write_attribute(vtkhdf_type, "Type", gid_block);

    int_vec version = {2, 1};
    write_attribute(version, "Version", 2, gid_block);
    
    hid_t gid = create_group_with_order("/VTKHDF/"+base+"/PointData");
    H5Gclose(gid);
    gid = create_group_with_order("/VTKHDF/"+base+"/CellData");
    H5Gclose(gid);
    gid = create_group_with_order("/VTKHDF/Assembly/"+base);
    H5Gclose(gid);
    add_soft_link("/VTKHDF/Assembly/"+base, base, block_path);

    if (base == "grid") {
        gid = create_group_with_order("/VTKHDF/"+base+"/FieldData");
        H5Gclose(gid);
        field_block = base;

        kind = "grid";
        has_grid = true;
        link_idx = 0;
        cell_type = NDIMS == 3 ? 10 : 5; // VTK_TETRA=10, VTK_TRIANGLE=5
        nnode_cell = NODES_PER_ELEM;

        nnode = var.nnode;
        nelem = var.nelem;

        write_vec3_dataset(*var.coord, "Points", nnode, Group::block);

        int_vec buffer;
        var.connectivity->pack_to(buffer);
        int* conn_ptr = buffer.data();
        int_vec int_tmp(conn_ptr, conn_ptr + nelem*nnode_cell);
        write_dataset(int_tmp, "Connectivity", nelem*nnode_cell, Group::block);
    } else {
        kind = "marker";
        // The blocks are numbered in file order: after the grid block, or from 0 in a file of
        // markers only, which keeps the field data in its first block.
        link_idx = (has_grid ? 1 : 0) + nmarker_blocks;
        if (!has_grid && nmarker_blocks == 0) {
            gid = create_group_with_order("/VTKHDF/"+base+"/FieldData");
            H5Gclose(gid);
            field_block = base;
        }
        ++nmarker_blocks;
        cell_type = 1; // VTK_VERTEX=1
        nnode_cell = 1;

        nnode = ms->get_nmarkers();
        nelem = nnode;

        array_t mcoord(nnode);
        ms->calculate_marker_coord(var, mcoord); // coordinate of markers
        write_vec3_dataset(mcoord, "Points", nnode, Group::block);

        int_vec int_tmp(nelem);
        for (int i=0; i<nelem; i++) int_tmp[i] = i;
        write_dataset(int_tmp, "Connectivity", nelem, Group::block);
    }

    int_vec offset(nelem+1);
    for (int i=0; i<nelem+1; ++i) offset[i] = nnode_cell*i;
    write_dataset(offset, "Offsets", nelem+1, Group::block);

    uchar_vec types(nelem, cell_type);
    write_dataset(types, "Types", nelem, Group::block);

    write_scalar(nnode, "NumberOfPoints");
    write_scalar(nelem, "NumberOfCells");
    write_scalar(nelem * nnode_cell, "NumberOfConnectivityIds");
    write_attribute(link_idx, "Index", gid_block);
    H5Gclose(gid_block);
    has_metadata = true;
}

template<typename T> struct H5Native;
template<> struct H5Native<int>            { static hid_t id() { return H5T_NATIVE_INT; } };
template<> struct H5Native<unsigned int>   { static hid_t id() { return H5T_NATIVE_UINT; } };
template<> struct H5Native<long>           { static hid_t id() { return H5T_NATIVE_LONG; } };
template<> struct H5Native<std::uint64_t>  { static hid_t id() { return H5T_NATIVE_UINT64; } };
template<> struct H5Native<float>          { static hid_t id() { return H5T_NATIVE_FLOAT; } };
template<> struct H5Native<double>         { static hid_t id() { return H5T_NATIVE_DOUBLE; } };
template<> struct H5Native<unsigned char>  { static hid_t id() { return H5T_NATIVE_UCHAR; } };
template<> struct H5Native<std::string>    { static hid_t id() { return H5T_C_S1; } };

template<typename T>
void HDF5Output::write_fieldData(const T& A, const std::string& name)
{
    std::string full_name = "/VTKHDF/" + field_block + "/FieldData/" + name;
    hid_t dtype_id = H5Native<T>::id();

    hsize_t one = 1;
    hid_t space_id = H5Screate_simple(1, &one, nullptr);
    hid_t dset_id = H5Dcreate2(file_id, full_name.c_str(), dtype_id, space_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    write_and_close(dset_id, dtype_id, &A, full_name);

    create_virtual_dataset(full_name, name, space_id, dtype_id);

    H5Sclose(space_id);
}

template
void HDF5Output::write_fieldData<int>(const int& A, const std::string& name);
template
void HDF5Output::write_fieldData<double>(const double& A, const std::string& name);
template
void HDF5Output::write_fieldData<long>(const long& A, const std::string& name);
template
void HDF5Output::write_fieldData<std::uint64_t>(const std::uint64_t& A, const std::string& name);


// scalear
template<typename T>
void HDF5Output::write_attribute(const T& A, const std::string& name, hid_t& vtkgrpBlock_id)
{
    hid_t dtype_id = H5Native<T>::id();
    hid_t space_id = H5Screate(H5S_SCALAR);
    hid_t attr_id = H5Acreate2(vtkgrpBlock_id, name.c_str(), dtype_id, space_id, H5P_DEFAULT, H5P_DEFAULT);

    H5Awrite(attr_id, dtype_id, &A);

	H5Aclose(attr_id);
	H5Sclose(space_id);
}

void HDF5Output::write_attribute(const std::string& A, const std::string& name, hid_t& vtkgrpBlock_id)
{
    // for string type, create a copy to avoid closing H5T_C_S1 later
    hid_t str_t = H5Tcopy(H5T_C_S1);
    H5Tset_size(str_t, H5T_VARIABLE);

    hid_t space_id = H5Screate(H5S_SCALAR);
    hid_t attr_id = H5Acreate2(vtkgrpBlock_id, name.c_str(), str_t, space_id, H5P_DEFAULT, H5P_DEFAULT);
    
    // For variable-length strings, HDF5 expects a pointer to a C string (const char*)
    const char* c_str = A.c_str();
    H5Awrite(attr_id, str_t, &c_str);
    
    H5Aclose(attr_id);
    H5Sclose(space_id);
    H5Tclose(str_t);
}

// 1D array
template<typename T>
void HDF5Output::write_attribute(const std::vector<T>& A, const std::string& name, hsize_t len, hid_t& vtkgrpBlock_id)
{
    hid_t dtype_id = H5Native<T>::id();
    hid_t space_id = H5Screate_simple(1, &len, nullptr);
    hid_t attr_id = H5Acreate2(vtkgrpBlock_id, name.c_str(), dtype_id, space_id, H5P_DEFAULT, H5P_DEFAULT);

    H5Awrite(attr_id, dtype_id, A.data());

	H5Aclose(attr_id);
	H5Sclose(space_id);
}

// explicit instantiation
template void HDF5Output::write_attribute<int>(const int& A, const std::string& name, hid_t& vtkgrpBlock_id);
template void HDF5Output::write_attribute<double>(const double& A, const std::string& name, hid_t& vtkgrpBlock_id);
template void HDF5Output::write_attribute<uint>(const uint& A, const std::string& name, hid_t& vtkgrpBlock_id);
template void HDF5Output::write_attribute<int>(const int_vec& A, const std::string& name, hsize_t len, hid_t& vtkgrpBlock_id);

// 1D array
template<typename T>
void HDF5Output::write_scalar(const T &A, const std::string& name)
{
    std::string full_name = dataset_path(Group::block, 0, name);
    hid_t dtype_id = H5Native<T>::id();

    hsize_t one = 1;
    hid_t space_id = H5Screate_simple(1, &one, nullptr);
    hid_t dset_id = H5Dcreate2(file_id, full_name.c_str(), dtype_id, space_id, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    write_and_close(dset_id, dtype_id, &A, full_name);

    if (name != "NumberOfConnectivityIds") {
        std::string vis_name = name;
        bool is_field = false;
        if (kind == "marker") {
            if (name == "NumberOfPoints") {
                vis_name = block_base + ".nmarkers";
                is_field = true;
            } else if (name == "NumberOfCells") {
                // do nothing
            } else {
                create_virtual_dataset(full_name, vis_name, space_id, dtype_id);
            }
        } else if (kind == "grid") {
            if (name == "NumberOfPoints") {
                vis_name = "nnode";
                is_field = true;
            } else if (name == "NumberOfCells") {
                vis_name = "nelem";
                is_field = true;
            } else {
                create_virtual_dataset(full_name, vis_name, space_id, dtype_id);
            }
        }
        
        if (is_field) {
            create_virtual_dataset(full_name, vis_name, space_id, dtype_id); // Create at root for restart/legacy
            std::string field_name = "/VTKHDF/" + field_block + "/FieldData/" + vis_name;
            create_virtual_dataset(full_name, field_name, space_id, dtype_id); // Create in FieldData for ParaView
        }
    }
    H5Sclose(space_id);
}

template
void HDF5Output::write_scalar<int>(const int& A, const std::string& name);
template
void HDF5Output::write_scalar<double>(const double& A, const std::string& name);

// The rows to write of a point or cell array that holds size rows: the current block's points
// or cells, checked against size.
hsize_t HDF5Output::group_length(Group group, std::size_t size, const char *name) const
{
    if (!has_metadata)
        die_error(EXIT_INTERNAL_ASSERT, "Output: ", name, " is written before its block's metadata.");
    const bool is_point = (group == Group::point);
    const std::size_t n = is_point ? nnode : nelem;
    // A marker array holds its reserved space; a mesh array, exactly its rows.
    if (kind == "marker" ? size < n : size != n)
        die_error(EXIT_INTERNAL_ASSERT, "Output: ", name, " has ", size, " values for ", n,
                  is_point ? " points." : " cells.");
    return n;
}

// The root name of an array of the current block, which the restart and the Python readers use.
std::string HDF5Output::root_name(const char *name) const
{
    if (std::string(name) != "Points") return name;
    return kind == "grid" ? "coordinate" : block_base + ".coord";
}

HDF5Output::CheckpointScope::CheckpointScope(HDF5Output &o) : out(o)
{
    if (H5Lexists(out.file_id, "/Checkpoint", H5P_DEFAULT) <= 0)
        H5Gclose(out.create_group_with_order("/Checkpoint"));
    out.in_checkpoint = true;
}

// The path of an array: in /Checkpoint inside a CheckpointScope, else in the current block.
std::string HDF5Output::dataset_path(Group group, hsize_t len, const std::string& name) const
{
    if (in_checkpoint) return "/Checkpoint/" + name;
    return "/VTKHDF/" + block_base + "/" + group_path(group, len) + name;
}

// The group of the current block that an array of len rows goes into.
std::string HDF5Output::group_path(Group group, hsize_t len)
{
    // An empty array goes into the block, as ParaView refuses a group array of the wrong length.
    if (group == Group::block || len == 0) return "";
    return group == Group::point ? "PointData/" : "CellData/";
}

// Creates the dataset path of the shape space_id, compressed by HDF5's shuffle and deflate filters,
// and writes data to it. HDF5 runs the filters on one thread, so this does their work on all
// threads, chunk by chunk, and gives HDF5 the finished chunks.
void HDF5Output::write_compressed(const std::string& path, hid_t space_id, hid_t type, const void *data)
{
    hsize_t dims[2] = {0, 1};
    const int rank = H5Sget_simple_extent_dims(space_id, dims, nullptr);
    const hsize_t len = dims[0];
    // Larger chunks compress little better, and an array then has too few of them for the threads.
    const hsize_t chunk[2] = {std::min<hsize_t>(len, 2048), dims[1]};
    const hid_t dcpl_id = H5Pcreate(H5P_DATASET_CREATE);
    if (len > 0) {   // an empty dataset cannot be chunked
        H5Pset_chunk(dcpl_id, rank, chunk);
        H5Pset_shuffle(dcpl_id);
        H5Pset_deflate(dcpl_id, compression_level);
    }
    const hid_t dset_id = H5Dcreate2(file_id, path.c_str(), type, space_id, H5P_DEFAULT, dcpl_id, H5P_DEFAULT);
    if (dset_id < 0) die_writing(file_name, path);
    H5Pclose(dcpl_id);
    if (len > 0) {
        const std::size_t value_size = H5Tget_size(type), values = chunk[0] * chunk[1], chunk_size = values * value_size;
        const int nchunks = (len + chunk[0] - 1) / chunk[0], level = compression_level;
        const std::size_t capacity = compressBound(chunk_size);
        std::unique_ptr<Bytef[]> packed(new Bytef[nchunks * capacity]);   // not const: gcc 8 refuses that in shared()
        std::vector<uLongf> packed_size(nchunks, capacity);
        const Bytef *source = static_cast<const Bytef*>(data), *end = source + len * dims[1] * value_size;
        int failed = 0;
        #pragma omp parallel for default(none) schedule(dynamic) reduction(|:failed) \
            shared(packed, packed_size, source, end) firstprivate(value_size, values, chunk_size, nchunks, level, capacity)
        for (int c = 0; c < nchunks; ++c) {
            std::vector<Bytef> shuffled(chunk_size);   // zero past the last row
            const Bytef *from = source + c * chunk_size;
            const std::size_t held = std::min<std::size_t>(values, (end - from) / value_size);
            for (std::size_t b = 0; b < value_size; ++b)
                for (std::size_t v = 0; v < held; ++v)
                    shuffled[b * values + v] = from[v * value_size + b];
            failed |= compress2(&packed[c * capacity], &packed_size[c], shuffled.data(), chunk_size, level) != Z_OK;
        }
        if (failed) die_error(EXIT_IO_RW, "Compressing '", path, "' for '", file_name, "' failed.");
        for (int c = 0; c < nchunks; ++c) {
            const hsize_t offset[2] = {c * chunk[0], 0};
            if (H5Dwrite_chunk(dset_id, H5P_DEFAULT, 0, offset, packed_size[c], &packed[c * capacity]) < 0)
                die_writing(file_name, path);
        }
    }
    if (H5Dclose(dset_id) < 0) die_writing(file_name, path);
}

// 1D array
template<typename T>
void HDF5Output::write_dataset(const std::vector<T> &A, const char *name, hsize_t len, Group group)
{
    std::string full_name = dataset_path(group, len, name);

    hid_t space_id = H5Screate_simple(1, &len, nullptr);

    hid_t dtype_id = H5Native<T>::id();

    write_compressed(full_name, space_id, dtype_id, A.data());

    bool skip_virtual = (std::string(name) == "Offsets" || std::string(name) == "Types");
    if (kind == "marker" && std::string(name) == "Connectivity") skip_virtual = true;

    if (!skip_virtual) {
        if (std::string(name) == "Connectivity") {
            int len2D = len / nnode_cell;
            create_virtual_dataset(full_name, "connectivity", space_id, dtype_id, len2D, nnode_cell);
        } else {
            create_virtual_dataset(full_name, name, space_id, dtype_id, len);
        }
    }
    H5Sclose(space_id);
}

void HDF5Output::write_column_alias(const char *src, int ncols, int column, const char *name,
                                    hsize_t len, bool is_cell)
{
    const Group g = is_cell ? Group::cell : Group::point;
    const std::string group = "/VTKHDF/" + block_base + "/" +
        group_path(g, group_length(g, len, name));
    const std::string src_name = group + src;

    hsize_t src_dims[2] = {len, static_cast<hsize_t>(ncols)};
    hid_t src_space = H5Screate_simple(2, src_dims, nullptr);
    hsize_t start[2] = {0, static_cast<hsize_t>(column)}, count[2] = {len, 1};
    H5Sselect_hyperslab(src_space, H5S_SELECT_SET, start, nullptr, count, nullptr);
    hid_t vds_space = H5Screate_simple(1, &len, nullptr);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    if (H5Pset_virtual(dcpl, vds_space, ".", src_name.c_str(), src_space) < 0)
        die_error(EXIT_IO_RW, "H5Pset_virtual failed for '", name, "' on '", src_name, "'");

    // The dataset in its group, which ParaView reads, and the root alias that the readers use.
    for (const std::string& path : {group + name, std::string(name)}) {
        hid_t dset = H5Dcreate2(file_id, path.c_str(), H5T_NATIVE_DOUBLE, vds_space,
                                H5P_DEFAULT, dcpl, H5P_DEFAULT);
        if (dset < 0) die_error(EXIT_IO_RW, "H5Dcreate2 failed for virtual dataset '", path, "'");
        H5Dclose(dset);
    }
    H5Pclose(dcpl);
    H5Sclose(vds_space);
    H5Sclose(src_space);
}

void HDF5Output::write_array_alias(const char *src, const char *name, bool is_cell)
{
    const Group g = is_cell ? Group::cell : Group::point;
    // src was written with the block's rows, so the link goes into src's group.
    const std::string group = "/VTKHDF/" + block_base + "/" +
        group_path(g, group_length(g, is_cell ? nelem : nnode, name));
    for (const std::string& prefix : {group, std::string()}) {
        const std::string from = prefix + src, to = prefix + name;
        if (H5Lcreate_hard(file_id, from.c_str(), file_id, to.c_str(), H5P_DEFAULT, H5P_DEFAULT) < 0)
            die_error(EXIT_IO_RW, "H5Lcreate_hard failed for '", to, "' on '", from, "'");
    }
}

static herr_t add_name(hid_t, const char *name, const H5L_info_t *, void *names)
{
    static_cast<std::set<std::string>*>(names)->insert(name);
    return 0;
}

static void add_group_names(hid_t file_id, std::set<std::string>& names, const char *group)
{
    if (H5Literate_by_name(file_id, group, H5_INDEX_NAME, H5_ITER_NATIVE, nullptr, add_name, &names,
                           H5P_DEFAULT) < 0)
        die_error(EXIT_IO_RW, "cannot list the group ", group, " of an HDF5 file.");
}

void HDF5Output::add_names(std::set<std::string>& names, const char *group) const
{
    add_group_names(file_id, names, group);
}

// 2D array
template<typename T, int N>
void HDF5Output::write_dataset(const Array2D<T, N>& A, const char *name, hsize_t len, Group group)
{
    std::string full_name = dataset_path(group, len, name);

    hsize_t dims[2] = { len, (hsize_t)N };
    hid_t space_id = H5Screate_simple(2, dims, nullptr);

    hid_t dtype_id = H5Native<T>::id();

    static std::vector<T> buffer;
    A.pack_to(buffer, len);
    write_compressed(full_name, space_id, dtype_id, buffer.data());

    create_virtual_dataset(full_name, root_name(name), space_id, dtype_id, len, N);

    H5Sclose(space_id);
}

// explicit instantiation
template
void HDF5Output::write_dataset<int>(const int_vec& A, const char *name, hsize_t, Group);
template
void HDF5Output::write_dataset<double>(const double_vec& A, const char *name, hsize_t, Group);
template
void HDF5Output::write_dataset<uint>(const std::vector<uint>& A, const char *name, hsize_t, Group);
template
void HDF5Output::write_dataset<unsigned char>(const std::vector<unsigned char>& A, const char *name, hsize_t, Group);
template
void HDF5Output::write_dataset<double,NDIMS>(const Array2D<double,NDIMS>& A, const char *name, hsize_t, Group);
template
void HDF5Output::write_dataset<double,NSTR>(const Array2D<double,NSTR>& A, const char *name, hsize_t, Group);
#ifdef THREED // when 2d, NSTR == NODES_PER_ELEM == 3
template
void HDF5Output::write_dataset<double,NODES_PER_ELEM>(const Array2D<double,NODES_PER_ELEM>& A, const char *name, hsize_t, Group);
#endif
template
void HDF5Output::write_dataset<double,1>(const Array2D<double,1>& A, const char *name, hsize_t, Group);
template
void HDF5Output::write_dataset<int,NODES_PER_ELEM>(const Array2D<int,NODES_PER_ELEM>& A, const char *name, hsize_t, Group);
template
void HDF5Output::write_dataset<int,NDIMS>(const Array2D<int,NDIMS>& A, const char *name, hsize_t, Group);
template
void HDF5Output::write_dataset<int,1>(const Array2D<int,1>& A, const char *name, hsize_t, Group);

void HDF5Output::write_vec3_dataset(const Array2D<double,NDIMS>& A, const char *name, hsize_t len,
                                    Group group)
{
#ifdef THREED
    write_dataset(A, name, len, group);
#else
    // ParaView draws only 3-component vectors: the block's array is a 3-column virtual dataset of
    // the readers' 2-column root array; the unmapped third column reads 0 and takes no space.
    const std::string full_name = dataset_path(group, len, name);
    const std::string root = root_name(name);

    hsize_t dims[2] = {len, NDIMS};
    hid_t space_id = H5Screate_simple(2, dims, nullptr);
    std::vector<double> buffer;
    A.pack_to(buffer, len);
    write_compressed(root, space_id, H5T_NATIVE_DOUBLE, buffer.data());

    hsize_t vds_dims[2] = {len, VTK_VECTOR_SIZE};
    hid_t vds_space = H5Screate_simple(2, vds_dims, nullptr);
    hsize_t start[2] = {0, 0};
    H5Sselect_hyperslab(vds_space, H5S_SELECT_SET, start, nullptr, dims, nullptr);
    hid_t vds_dcpl = H5Pcreate(H5P_DATASET_CREATE);
    const double zero = 0;
    H5Pset_fill_value(vds_dcpl, H5T_NATIVE_DOUBLE, &zero);
    if (H5Pset_virtual(vds_dcpl, vds_space, ".", ("/" + root).c_str(), space_id) < 0)
        die_error(EXIT_IO_RW, "H5Pset_virtual failed for '", full_name, "' on '", root, "'");
    hid_t vds_id = H5Dcreate2(file_id, full_name.c_str(), H5T_NATIVE_DOUBLE, vds_space,
                              H5P_DEFAULT, vds_dcpl, H5P_DEFAULT);
    if (vds_id < 0) die_error(EXIT_IO_RW, "H5Dcreate2 failed for virtual dataset '", full_name, "'");
    H5Dclose(vds_id);
    H5Pclose(vds_dcpl);
    H5Sclose(vds_space);
    H5Sclose(space_id);
#endif
}

// scaler
void HDF5Output::create_virtual_dataset(const std::string& src_name, const std::string& dest_name, hid_t& src_space_id, hid_t& dtype_id)
{
    hsize_t one = 1;
    hid_t vds_space_id = H5Screate_simple(1, &one, nullptr);
    hid_t vds_dcpl = H5Pcreate(H5P_DATASET_CREATE);
    // hid_t file_id = h5_file.getId();

    herr_t status = H5Pset_virtual(vds_dcpl, vds_space_id, ".", src_name.c_str(), src_space_id);

    hid_t vds_dset_id = H5Dcreate2(file_id, dest_name.c_str(), dtype_id, vds_space_id, H5P_DEFAULT, vds_dcpl, H5P_DEFAULT);

    H5Dclose(vds_dset_id);
    H5Pclose(vds_dcpl);
    H5Sclose(vds_space_id);
}

// 1D array
void HDF5Output::create_virtual_dataset(const std::string& src_name, const std::string& dest_name, hid_t& space_id, hid_t& dtype_id, hsize_t len)
{
    hsize_t vds_dims[1] = { len };
    hid_t vds_space_id = H5Screate_simple(1, vds_dims, nullptr);

    hid_t vds_dcpl = H5Pcreate(H5P_DATASET_CREATE);
    hid_t src_space_id = H5Scopy(space_id);

    herr_t status = H5Pset_virtual(vds_dcpl, vds_space_id, ".", src_name.c_str(), src_space_id);

    hid_t vds_dset_id = H5Dcreate2(file_id, dest_name.c_str(), dtype_id, vds_space_id, H5P_DEFAULT, vds_dcpl, H5P_DEFAULT);

    H5Dclose(vds_dset_id);
    H5Pclose(vds_dcpl);
    H5Sclose(vds_space_id);
    H5Sclose(src_space_id);
}

// 2D array
void HDF5Output::create_virtual_dataset(const std::string& src_name, const std::string& dest_name, hid_t& space_id, hid_t& dtype_id, hsize_t len, int N)
{
    hsize_t vds_dims[2] = { len, static_cast<hsize_t>(N) };
    hid_t vds_space_id = H5Screate_simple(2, vds_dims, nullptr);

    hid_t vds_dcpl = H5Pcreate(H5P_DATASET_CREATE);
    hid_t src_space_id = H5Scopy(space_id);

    herr_t status = H5Pset_virtual(vds_dcpl, vds_space_id, ".", src_name.c_str(), src_space_id);
    if (status < 0) {
        std::cerr << "Error setting virtual dataset mapping for " << dest_name << "\n";
    }

    hid_t vds_dset_id = H5Dcreate2(file_id, dest_name.c_str(), dtype_id, vds_space_id, H5P_DEFAULT, vds_dcpl, H5P_DEFAULT);
    if (vds_dset_id < 0) {
        std::cerr << "Error creating virtual dataset " << dest_name << "\n";
    }

    H5Dclose(vds_dset_id);
    H5Sclose(src_space_id);
    H5Pclose(vds_dcpl);
    H5Sclose(vds_space_id);
}

HDF5Input::HDF5Input(const char *filename)
{
    hid_t fapl_id = H5Pcreate(H5P_FILE_ACCESS);
    // Locking off so a restart can read a file ParaView holds open; the trade-off is
    // spelled out in the HDF5Output constructor above.
#if H5_VERSION_GE(1, 10, 7)
    H5Pset_file_locking(fapl_id, false, true);
#endif
    file_id = H5Fopen(filename, H5F_ACC_RDONLY, fapl_id);
    H5Pclose(fapl_id);
    if (file_id < 0) {
        die_error(EXIT_IO_OPEN, "cannot open HDF5 file for reading: ", filename);
    }

    read_header();
}

// The integer attribute NAME of the file.
static int read_int_attribute(hid_t file_id, const char *name)
{
    hid_t attr = H5Aopen(file_id, name, H5P_DEFAULT);
    int value = -1;   // stays so when the attribute is not an integer
    H5Aread(attr, H5T_NATIVE_INT, &value);
    H5Aclose(attr);
    return value;
}

void HDF5Input::read_header()
{
    if (H5Aexists(file_id, "ndims") <= 0) {
        die(EXIT_IO_RESTART, "missing attribute ndims in HDF5 file");
    }
    const int ndims = read_int_attribute(file_id, "ndims");
    if (ndims != NDIMS) {
        die_error(EXIT_IO_RESTART, "mismatching ndims in HDF5 file\n", "  Expect: ", NDIMS,
                  "  Got: ", ndims);
    }

    if (H5Aexists(file_id, "revision") <= 0) {
        die(EXIT_IO_RESTART, "missing attribute revision in HDF5 file");
    }
    const int revision = read_int_attribute(file_id, "revision");
    // A file without the attribute is of a build before RESTART_REVISION: 0.
    const int restart_revision = H5Aexists(file_id, "restart_revision") > 0 ?
        read_int_attribute(file_id, "restart_revision") : 0;
    // An earlier restart revision is restart()'s to read or refuse (missing_records).
    if (revision != FILE_REVISION || restart_revision > RESTART_REVISION) {
        die_error(EXIT_IO_RESTART, "mismatching revision in HDF5 file\n", "  Expect: ",
                  FILE_REVISION, ".", RESTART_REVISION, "  Got: ", revision, ".", restart_revision,
                  (revision > FILE_REVISION || (revision == FILE_REVISION && restart_revision > RESTART_REVISION))
                  ? "\n  A later build wrote it: restart it with that build."
                  : "\n  utils/convert_checkpoint.py converts the checkpoint of an earlier revision.");
    }
    restart_revision_ = restart_revision;
}

HDF5Input::~HDF5Input()
{
    if (file_id >= 0) {
        H5Fclose(file_id);
        file_id = -1;
    }
}


bool HDF5Input::has_array(const char *name) const
{
    return H5Lexists(file_id, name, H5P_DEFAULT) > 0;
}

std::string HDF5Input::read_text(const char *name)
{
    mark_read(name);
    const hid_t dset = H5Dopen2(file_id, name, H5P_DEFAULT);
    if (dset < 0) die_error(EXIT_IO_RESTART, "cannot open dataset: ", name);
    const hid_t type = H5Dget_type(dset);
    if (H5Tget_class(type) != H5T_STRING || H5Tis_variable_str(type) > 0)
        die_error(EXIT_IO_RESTART, name, " is not a fixed-length string");
    std::string text(H5Tget_size(type), '\0');
    if (H5Dread(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, &text[0]) < 0)
        die_error(EXIT_IO_RW, "failed to read dataset: ", name);
    H5Tclose(type);
    H5Dclose(dset);
    text.erase(text.find_last_not_of('\0') + 1);
    return text;
}

void HDF5Input::add_names(std::set<std::string>& names) const
{
    add_group_names(file_id, names, "/");
}

bool HDF5Input::same_object(const char *a, const char *b) const
{
#if H5_VERSION_GE(1, 12, 0)
    H5O_info2_t ia, ib;
    if (H5Oget_info_by_name3(file_id, a, &ia, H5O_INFO_BASIC, H5P_DEFAULT) < 0 ||
        H5Oget_info_by_name3(file_id, b, &ib, H5O_INFO_BASIC, H5P_DEFAULT) < 0)
        die_error(EXIT_IO_RW, "cannot get the objects of ", a, " and ", b);
    int cmp = 0;
    if (H5Otoken_cmp(file_id, &ia.token, &ib.token, &cmp) < 0)
        die_error(EXIT_IO_RW, "cannot compare the objects of ", a, " and ", b);
    return cmp == 0;
#else
    // HDF5 1.10 names an object by its address in the file.
    H5O_info_t ia, ib;
    if (H5Oget_info_by_name(file_id, a, &ia, H5P_DEFAULT) < 0 ||
        H5Oget_info_by_name(file_id, b, &ib, H5P_DEFAULT) < 0)
        die_error(EXIT_IO_RW, "cannot get the objects of ", a, " and ", b);
    return ia.addr == ib.addr;
#endif
}

std::size_t HDF5Input::rows(const char *name) const
{
    if (!has_array(name)) return 0;
    hid_t dset_id = H5Dopen2(file_id, name, H5P_DEFAULT);
    if (dset_id < 0) die_error(EXIT_IO_RW, "cannot open dataset: ", name);
    hid_t space_id = H5Dget_space(dset_id);
    hsize_t dims[2] = {0, 0};
    if (space_id < 0 || H5Sget_simple_extent_dims(space_id, dims, nullptr) < 1)
        die_error(EXIT_IO_RW, "cannot get the dimensions of ", name);
    H5Sclose(space_id);
    H5Dclose(dset_id);
    return dims[0];
}

template <typename T>
void HDF5Input::read_scalar(T& A, const std::string& name)
{
    mark_read(name);
    hid_t dset_id = H5Dopen2(file_id, name.c_str(), H5P_DEFAULT);
    if (dset_id < 0) {
        die_error(EXIT_IO_RW, "cannot open dataset: ", name);
    }
    hid_t space_id = H5Dget_space(dset_id);
    if (space_id < 0) {
        H5Dclose(dset_id);
        die_error(EXIT_IO_RW, "cannot get dataspace for ", name);
    }
    int rank = H5Sget_simple_extent_ndims(space_id);
    if (rank < 0) {
        H5Sclose(space_id); H5Dclose(dset_id);
        die_error(EXIT_IO_RESTART, "cannot get rank for ", name);
    }
    if (rank == 0 || rank > 1) {
        H5Sclose(space_id); H5Dclose(dset_id);
        die_error(EXIT_IO_RW, "dataset rank mismatch for ", name, ", expected rank 1, got ", rank);
    }

    hid_t mspace_id =  H5Screate(H5S_SCALAR);

    if (mspace_id < 0) {
        H5Sclose(space_id); H5Dclose(dset_id);
        die_error(EXIT_IO_RW, "cannot create memspace for ", name);
    }

    hid_t dtype_id = H5Native<T>::id();

    if (H5Dread(dset_id, dtype_id, mspace_id, space_id, H5P_DEFAULT, &A) < 0) {
        H5Sclose(mspace_id); H5Sclose(space_id); H5Dclose(dset_id);
        die_error(EXIT_IO_RW, "failed to read dataset: ", name);
    }

    H5Sclose(mspace_id);
    H5Sclose(space_id);
    H5Dclose(dset_id);
}

template
void HDF5Input::read_scalar<int>(int& A, const std::string& name);
template
void HDF5Input::read_scalar<double>(double& A, const std::string& name);
template
void HDF5Input::read_scalar<std::uint64_t>(std::uint64_t& A, const std::string& name);

template <typename T>
void HDF5Input::read_array(std::vector<T>& A, const char *name, std::size_t size)
{
    mark_read(name);
    size = size > 0 ? size : A.size();
    if (size == 0) {
        die_error(EXIT_IO_RW, "array size is 0: ", name);
    }

    hid_t dset_id = H5Dopen2(file_id, name, H5P_DEFAULT);
    if (dset_id < 0) {
        die_error(EXIT_IO_RW, "cannot open dataset: ", name);
    }
    hid_t space_id = H5Dget_space(dset_id);
    if (space_id < 0) {
        H5Dclose(dset_id);
        die_error(EXIT_IO_RW, "cannot get dataspace for ", name);
    }
    int rank = H5Sget_simple_extent_ndims(space_id);
    if (rank != 1) {
        H5Sclose(space_id); H5Dclose(dset_id);
        die_error(EXIT_IO_RESTART, "dataset rank mismatch for ", name,
                  ", expected rank 0 or 1, got ", rank);
    }
    hsize_t dims[1];
    H5Sget_simple_extent_dims(space_id, dims, nullptr);
    if (dims[0] != size) {
        die_error(EXIT_IO_RW, "array size is not matched: ", name, " (file dim = ", dims[0],
                  ", expected = ", size, ")");
    }

    hid_t mspace_id = H5Screate_simple(1, dims, nullptr);
    hid_t dtype_id = H5Native<T>::id();

    if (H5Dread(dset_id, dtype_id, mspace_id, space_id, H5P_DEFAULT, A.data()) < 0) {
        H5Sclose(mspace_id); H5Sclose(space_id); H5Dclose(dset_id);
        die_error(EXIT_IO_RW, "failed to read dataset: ", name);
    }

    H5Sclose(mspace_id);
    H5Sclose(space_id);
    H5Dclose(dset_id);
}


template <typename T, int N>
void HDF5Input::read_array(Array2D<T,N>& A, const char *name, std::size_t size)
{
    mark_read(name);
    /* The caller must ensure A is of right size to hold the array */

    size = size > 0 ? size : A.size();
    if (A.size() == 0) {
        die_error(EXIT_IO_RW, "array size is 0: ", name);
    }

    hid_t dset_id = H5Dopen2(file_id, name, H5P_DEFAULT);
    if (dset_id < 0) {
        die_error(EXIT_IO_RW, "cannot open dataset: ", name);
    }
    hid_t space_id = H5Dget_space(dset_id);
    if (space_id < 0) {
        H5Dclose(dset_id);
        die_error(EXIT_IO_RW, "cannot get dataspace for ", name);
    }
    int rank = H5Sget_simple_extent_ndims(space_id);
    if (rank != 2) {
        die_error(EXIT_IO_RESTART, "dataset rank mismatch for ", name, ", expected 2 dims, got ",
                  rank);
    }

    hsize_t dims[2];
    H5Sget_simple_extent_dims(space_id, dims, nullptr);
    if (dims[0] != size || dims[1] != static_cast<hsize_t>(N)) {
        die_error(EXIT_IO_RW, "dataset dimensions mismatch for ", name, ": file dims = (", dims[0],
                  ", ", dims[1], "), expected (", size, ", ", N, ")");
    }
    hid_t mspace_id = H5Screate_simple(2, dims, nullptr);
    hid_t dtype_id = H5Native<T>::id();

    static std::vector<T> buffer;
    std::size_t total_elements = size * N;
    if (buffer.size() < total_elements)
        buffer.resize(total_elements);

    if (H5Dread(dset_id, dtype_id, mspace_id, space_id, H5P_DEFAULT, buffer.data()) < 0) {
        H5Sclose(mspace_id); H5Sclose(space_id); H5Dclose(dset_id);
        die_error(EXIT_IO_RW, "failed to read dataset: ", name);
    }

    A.load_from_buffer(buffer.data(), size, false);

    H5Sclose(mspace_id);
    H5Sclose(space_id);
    H5Dclose(dset_id);
}

// explicit instantiation
template
void HDF5Input::read_array<double>(double_vec& A, const char *name, std::size_t size);
template
void HDF5Input::read_array<int>(int_vec& A, const char *name, std::size_t size);
template
void HDF5Input::read_array<double,NDIMS>(Array2D<double,NDIMS>& A, const char *name, std::size_t size);
template
void HDF5Input::read_array<double,NSTR>(Array2D<double,NSTR>& A, const char *name, std::size_t size);
#ifdef THREED // when 2d, NSTR == NODES_PER_ELEM == 3
template
void HDF5Input::read_array<double,NODES_PER_ELEM>(Array2D<double,NODES_PER_ELEM>& A, const char *name, std::size_t size);
#endif
template
void HDF5Input::read_array<double,1>(Array2D<double,1>& A, const char *name, std::size_t size);
template
void HDF5Input::read_array<int,NDIMS>(Array2D<int,NDIMS>& A, const char *name, std::size_t size);
template
void HDF5Input::read_array<int,NODES_PER_ELEM>(Array2D<int,NODES_PER_ELEM>& A, const char *name, std::size_t size);
template
void HDF5Input::read_array<int,1>(Array2D<int,1>& A, const char *name, std::size_t size);
