#ifndef DYNEARTHSOL3D_BINARYIO_HPP
#define DYNEARTHSOL3D_BINARYIO_HPP

#include <set>
#include <string>

#include "H5Lpublic.h"
#include "H5Gpublic.h"
#include "H5Ppublic.h"
#include "H5Tpublic.h"
#include "H5Fpublic.h"
#include "H5Apublic.h"
#include "H5Spublic.h"
#include "array2d.hpp"

// Layout revision of the frame files: each file's "revision" attribute, which the readers
// and a restart check. Bump it whenever the layout changes.
#define FILE_REVISION 5
// Revision of the data that a restart reads, within one FILE_REVISION: each file's
// "restart_revision" attribute, which only a restart checks. Bump it when a restart reads a
// new record, or another meaning from one, but not for a record that only an optional feature
// writes and whose absence means that it was off; a new FILE_REVISION sets it back to 0.
// 1: max_surf_vel; a top element's volume_old carries the growth by the surface move.
// 2: side wall support reference.
// 3: mixture version and the mixed-frame pore coordinate.
// 4: the earthquake tracker of a run with rate-and-state friction; the coupling of one with GoSPL.
// 5: the cfg, defaults and build texts of /provenance.
// 6: volume_ref, of a run with a moving mesh.
#define RESTART_REVISION 6
// The first restart revision whose frames hold the cfg, defaults and build texts of /provenance:
// a restart reads them (get_input_parameters()) from a frame of this revision on.
#define RECORDS_RESTART_REVISION 5
// A file of an earlier restart revision opens too: restart() reads it or refuses it
// (missing_records in dynearthsol.cxx).
// utils/convert_checkpoint.py holds both for the Python tools and tests; a bump goes there too,
// with the record it gives an earlier frame (tests/functional/restart_every_frame.py checks it).

struct BuildInfo;
struct CpuInfo;
struct DeviceInfo;

void rename_to_old_backup(const char *filename);


class HDF5Output
{
private:
    hid_t file_id = -1;
    const std::string file_name;
    const bool backs_up;
    const int compression_level;
    long nnode = 0, nelem = 0, nnode_cell = 0;
    bool has_metadata = false;
    bool has_grid = false;   // the file holds the grid block
    int nmarker_blocks = 0;  // marker blocks written so far
    std::string kind, block_base;
    std::string field_block;   // the block that holds the file's field data
    bool in_checkpoint = false;  // a CheckpointScope is open

    // Where a block's array goes: into the block itself (its structure and its scalars), its
    // PointData or its CellData. Inside a CheckpointScope, every array goes to /Checkpoint.
    enum class Group { block, point, cell };

    std::string part_name() const { return file_name + ".part"; }
    void write_header();
    hsize_t group_length(Group group, std::size_t size, const char *name) const;
    static std::string group_path(Group group, hsize_t len);
    std::string dataset_path(Group group, hsize_t len, const std::string& name) const;
    std::string root_name(const char *name) const;

    void write_and_close(hid_t dset_id, hid_t type, const void *data, const std::string& path);
    void write_compressed(const std::string& path, hid_t space_id, hid_t type, const void *data);
    template <typename T>
    void write_dataset(const std::vector<T>& A, const char *name, hsize_t len, Group group);
    template <typename T, int N>
    void write_dataset(const Array2D<T,N>& A, const char *name, hsize_t len, Group group);
    void write_vec3_dataset(const Array2D<double,NDIMS>& A, const char *name, hsize_t len,
                            Group group);

public:
    // The data go to <filename>.part: close() completes that file and publish() gives it its name,
    // so <filename> is always a complete file. rename_if_exists: publish() first keeps an existing
    // one (rename_to_old_backup()).
    HDF5Output(const char *filename, const int hdf5_compression_level,
               const bool rename_if_exists=false);
    ~HDF5Output();
    void close();   // ends the run if the file is not completely on disk
    void publish();   // after close()

    // While one lives, the arrays written go to the file's /Checkpoint group, outside /VTKHDF,
    // so ParaView does not list the restart state; each keeps its root name for the readers. A
    // point or cell array is still checked against the block's rows.
    class CheckpointScope
    {
        HDF5Output &out;
    public:
        explicit CheckpointScope(HDF5Output &o);
        ~CheckpointScope() { out.in_checkpoint = false; }
    };

    template<typename T>
    void write_fieldData(const T& A, const std::string& name);

    template <typename T>
    void write_scalar(const T& A, const std::string& name);

    // The group sets the length: the block's points or cells. A marker array may hold more rows
    // than markers (its reserved space); the rows past the markers are not written.

    // One value per node (or per marker, in a marker block), into PointData.
    template <typename Array>
    void write_point_array(const Array& A, const char *name)
    { write_dataset(A, name, group_length(Group::point, A.size(), name), Group::point); }

    // One value per element, into CellData.
    template <typename Array>
    void write_cell_array(const Array& A, const char *name)
    { write_dataset(A, name, group_length(Group::cell, A.size(), name), Group::cell); }

    // A checkpoint array of any other length (per segment, per top facet, the side profiles),
    // whole; written only inside a CheckpointScope, so it goes to /Checkpoint.
    template <typename Array>
    void write_aux_array(const Array& A, const char *name)
    { write_dataset(A, name, A.size(), Group::block); }

    // A nodal vector, into PointData; in 2D with a zero third component, for ParaView's glyphs.
    void write_point_vec_array(const Array2D<double,NDIMS>& A, const char *name)
    { write_vec3_dataset(A, name, group_length(Group::point, A.size(), name), Group::point); }

    // A vector per element, into CellData; in 2D with a zero third component, as above.
    void write_cell_vec_array(const Array2D<double,NDIMS>& A, const char *name)
    { write_vec3_dataset(A, name, group_length(Group::cell, A.size(), name), Group::cell); }

    // name: one column of the len x ncols double array src of the same group, stored as an HDF5
    // virtual dataset, which holds no data of its own. is_cell: src is an element array.
    void write_column_alias(const char *src, int ncols, int column, const char *name, hsize_t len,
                            bool is_cell);

    // name: a second name of the point or cell array src, as an HDF5 hard link, in the group and
    // at the root. is_cell: src is an element array.
    void write_array_alias(const char *src, const char *name, bool is_cell);

    void write_attribute(const std::string& A, const std::string& name, hid_t& vtkgrpBlock_id);
    template <typename T>
    void write_attribute(const T& A, const std::string& name, hid_t& vtkgrpBlock_id);
    template <typename T>
    void write_attribute(const std::vector<T>& A, const std::string& name, hsize_t len, hid_t& vtkgrpBlock_id);

    void write_block_metadata(const Variables& var, const std::string& base, MarkerSet* ms = nullptr);

    // peak_rss_gib: the caller's running peak, which this write's rss sample may raise.
    void write_run_provenance(const BuildInfo& build, const CpuInfo& cpu,
                              const DeviceInfo& dev, const std::string& restart_from,
                              double& peak_rss_gib);

    // A text as one fixed-length string dataset, for h5dump -b to return byte for byte.
    void write_text(const std::string& path, const std::string& text);

    void create_virtual_dataset(const std::string& src_name, const std::string& dest_name, hid_t& src_space_id, hid_t& dtype_id);
    void create_virtual_dataset(const std::string& src_name, const std::string& dest_name, hid_t& space_id, hid_t& dtype_id, hsize_t len);
    void create_virtual_dataset(const std::string& src_name, const std::string& dest_name, hid_t& space_id, hid_t& dtype_id, hsize_t len, int N);

    // Adds the names in a group of the file. The root has one for every array and scalar.
    void add_names(std::set<std::string>& names, const char *group = "/") const;

    void add_soft_link(const std::string& assemblyNodePath, const std::string& linkName,
                        const std::string& targetAbsPath);
    hid_t create_group_with_order(const std::string& path);
};

class HDF5Input
{
private:
    hid_t file_id = -1;
    int restart_revision_ = -1;
    std::set<std::string> read_;

    void read_header();

public:
    HDF5Input(const char *filename);
    ~HDF5Input();

    // The file's restart revision, at most RESTART_REVISION.
    int restart_revision() const { return restart_revision_; }

    bool has_array(const char *name) const;
    // The text of a string dataset that HDF5Output::write_text() wrote, without the NULs that pad it.
    std::string read_text(const char *name);
    // Adds the names at the root of the file, which has one for every array and scalar.
    void add_names(std::set<std::string>& names) const;
    // Whether read_scalar() or read_array() read name; has_array() alone does not count.
    bool was_read(const std::string& name) const { return read_.count(name) > 0; }
    // Counts name as read, for a dataset that the restart leaves unread on purpose: only its
    // presence matters, or a changed input replaces it. check_restart() stops on any other,
    // in a build with fieldcheck=1.
    void mark_read(const std::string& name) { read_.insert(name); }
    // The rows of the array name; 0 if the file has no such array.
    std::size_t rows(const char *name) const;
    // Whether the names a and b are links to one object.
    bool same_object(const char *a, const char *b) const;

    template <typename T>
    void read_scalar(T& A, const std::string& name);

    template <typename T>
    void read_array(std::vector<T>& A, const char *name, std::size_t size = 0);

    template <typename T, int N>
    void read_array(Array2D<T,N>& A, const char *name, std::size_t size = 0);
};


#endif
