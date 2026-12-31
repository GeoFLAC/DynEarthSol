#ifndef DYNEARTHSOL3D_OUTPUT_HPP
#define DYNEARTHSOL3D_OUTPUT_HPP

#include <iosfwd>
#include <set>
#include <string>

#include "parameters.hpp"
#include "runtime_info.hpp"

class HDF5Output;
class HDF5Input;

// Prints field_table.hpp as markdown.
void print_field_table(std::ostream& out);

// The check_*() functions below do nothing in a build without fieldcheck=1, except for the warnings of
// check_restart(). Output::check_frame() is not called there.

// In init() and restart(), after the arrays are created and before their first use, and in
// check_remesh(): stops if the run holds a nodal, element or surface array that is not allocated.
void check_allocated(const Param& param, const Variables& var);

// Stops if a function of UPDATE_CALLS is still due. where: the start of the message.
void check_calls(const Variables& var, const char *where);

// At the end of remesh(): stops if it skipped a function of UPDATE_CALLS, if a field was not
// carried onto or rebuilt on the new mesh, or if a nodal or element array does not have its length.
void check_remesh(const Param& param, const Variables& var);

// At the end of restart(): stops if a field that the table says is read or rebuilt was not, or was
// rebuilt to another value than the frame's. Warns, in every build, of a known gap that makes the run
// continue in another way.
// markers: the file the markers came from.
void check_restart(const Param& param, const Variables& var, HDF5Input& bin,
                   const HDF5Input& markers);

class Output
{
#ifdef USEMPI
    friend class MpiSimulation;
#endif
private:
    const std::string &modelname;
    // Outlives this, like modelname.
    const Param &param_;
    const RunRecords records_;
    // "no", or "<model>:<frame>" -- the frame's own answer to "was this a restart?"
    const std::string restart_from;
    // Copied, unlike modelname: it spares callers from keeping the originals alive.
    const BuildInfo build;
    const CpuInfo cpu;
    const DeviceInfo dev;
    // The running peak rss (sample_rss_gib). Per process: a restart leg starts its own, and
    // the legs chain through restart_from.
    double peak_rss_gib;
    const int64_t start_time;
    const int average_interval;
    const bool has_marker_output;
    const int hdf5_compression_level;
    const bool may_overwrite_;
    const int start_frame_;
    int frame;
    bool run_started_ = false;
    int64_t run_time_ns;

    // The step of the last frame written, -1 if none.
    int last_frame_step_;

    // stuffs for averging fields
    // Whether this run has opened an averaging window, on a step with steps % interval == 1.
    // Never for an interval of 1: a one-step window is the step's own field.
    bool window_opened_;
    // A restart between mesh checks, until its first window opens: the mesh check before then
    // ends no full window (sim.is_waiting_for_full_window holds frames back from it).
    bool awaits_window_;
    double time0;
    array_t coord0;
    tensor_t strain0;
    tensor_t stress_avg;
    double_vec delta_plstrain_avg;
    // The averaged fields of step held_step_, -1 if none: of the window that ends on that step,
    // or of the frame a restart read; after a remesh of that step, on its new mesh.
    // The window buffers above stay as they are, so two frames of one step write the same.
    AveragedFields held_;
    int held_step_;
    int_vec warned_gaps_;   // the members whose known gap a frame already warned of

    void write_info(const Variables& var, double dt);
    // is_checkpoint: the frame holds the arrays a restart needs; false only for the frame
    // written at a fatal error.
    void _write(const Variables& var, bool is_checkpoint, bool disable_averaging=false,
                CheckpointStage stage=checkpoint_regular);
    // Stops if a frame's datasets are not those of field_table.hpp or in another group, if the run
    // skipped a function of UPDATE_CALLS, or if a derived field is stale.
    // checkpoint_names: the names of its /Checkpoint group.
    void check_frame(const Variables& var, const std::set<std::string>& names,
                     const std::set<std::string>& checkpoint_names);
    void write_checkpoint_arrays(HDF5Output& bin, const Variables& var, CheckpointStage stage,
                                 const std::string& filename) const;
    // Fills held_ from the window that ends on this step.
    void hold_window_averages(const Variables& var);
    // Shared with compact compute ranks; the caller waits before host use.
    static void average_fields(const Variables&, int interval, double& time0,
                               array_t& coord0, tensor_t& strain0,
                               tensor_t& stress_avg, double_vec& delta_plstrain_avg);

public:
    Output(const Param& param, const RunRecords& records, const BuildInfo& build, const CpuInfo& cpu,
           const DeviceInfo& dev, int64_t start_time,
           int start_frame);
    ~Output();
    void write(Variables& var);
    // stage: where in its step the state is, which a restart from this frame resumes.
    void write_exact(Variables& var, CheckpointStage stage=checkpoint_regular);
    // The frame of a fatal error, once the run started: the setup must not touch the frames of an
    // earlier run. The checks after the frame, which name the bad field, always run.
    void write_exact_error(const Variables& var);
    // The real run starts (start_manifest()).
    void start_run() { run_started_ = true; }
    void average_fields(Variables& var);
    // A restart: holds the averaged fields of the frame bin, if it has all of them.
    void read_averages(HDF5Input& bin, const Variables& var);
    // A restart from step steps.
    void resume_at(int steps) { awaits_window_ = average_interval > 1 && steps % average_interval != 0; }
    // Whether this mesh check ends a full window, past a restart between mesh checks.
    bool has_full_window() const { return !awaits_window_; }
    int last_frame_step() const { return last_frame_step_; }
    // The number of the last frame written.
    int last_frame() const { return frame - 1; }
    // The held averages of step, which a remesh carries to its new mesh; null if none.
    AveragedFields* held_averages(int step) { return held_step_ == step ? &held_ : nullptr; }
    // After a remesh that does not carry them: the held averages are of the old mesh.
    void drop_held_averages() { held_step_ = -1; }
    // The running peak with one more sample folded in, for the manifest's end record.
    double update_peak_rss_gib();

};

// "<modelname>.<kind>.NNNNNN.vtkhdf": kind is "save" for a frame, "marker" for its marker file.
std::string frame_filename(const std::string& modelname, const char *kind, int frame);

// Creates the missing directories of modelname; stops if it cannot, or cannot write there.
void create_output_directory(const std::string& modelname);


#endif
