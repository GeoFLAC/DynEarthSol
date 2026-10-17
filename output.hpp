#ifndef DYNEARTHSOL3D_OUTPUT_HPP
#define DYNEARTHSOL3D_OUTPUT_HPP

#include "parameters.hpp"
#include "runtime_info.hpp"

class HDF5Output;
class HDF5Input;

class Output
{
#ifdef USEMPI
    friend class MpiSimulation;
#endif
private:
    const std::string &modelname;
    // Outlives this, like modelname.
    const Param &param_;
    // "no", or "<model>:<frame>" -- the frame's own answer to "was this a restart?"
    const std::string restart_from;
    // Copied, unlike modelname: it spares callers from keeping the originals alive.
    const BuildInfo build;
    const CpuInfo cpu;
    const DeviceInfo dev;
    const Manifest manifest;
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
    // Run-3 Stage-0 accumulator monitor state (pc_efold_step .compaction column): previous
    // frame's |P_c|max and step count. -1 sentinels = no previous frame yet.
    double pc_prev_absmax_ = -1.0;
    int step_prev_ = -1;
    // The Anderson running totals at the previous .compaction frame (the aa_* columns are differences).
    int64_t aa_iters_prev_ = 0, aa_solves_prev_ = 0, aa_fb_substeps_prev_ = 0;
    // The last .compaction row's res_cb_rms, for control.compaction_checkerboard_warn / _stop in the time loop.
    double cf_cb_rms_ = 0.0;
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

    void write_info(const Variables& var, double dt);
    // Compaction-flow budget/diagnostics line per frame -> modelname.compaction: total melt, the melt ledger,
    // phi/pf extrema, limiter-saturation counts (doc/dev/compaction-flow-log.md). Compaction-flow runs only.
    void write_cf_budget(const Variables& var, double dt);
    // is_checkpoint: the frame holds the arrays a restart needs; false only for the frame
    // written at a fatal error.
    void _write(const Variables& var, bool is_checkpoint, bool disable_averaging=false,
                CheckpointStage stage=checkpoint_regular);
    void write_checkpoint_arrays(HDF5Output& bin, const Variables& var, CheckpointStage stage) const;
    // Fills held_ from the window that ends on this step.
    void hold_window_averages(const Variables& var);
    // Shared with compact compute ranks; the caller waits before host use.
    static void average_fields(const Variables&, int interval, double& time0,
                               array_t& coord0, tensor_t& strain0,
                               tensor_t& stress_avg, double_vec& delta_plstrain_avg);

public:
    Output(const Param& param, const BuildInfo& build, const CpuInfo& cpu,
           const DeviceInfo& dev, const Manifest& manifest, int64_t start_time,
           int start_frame);
    ~Output();
    void write(Variables& var);
    // Index of the frame file most recently written. write_exact() runs before the time
    // loop, so this is >= 0 by the time anything can ask.
    int last_frame() const { return frame - 1; }
    // stage: where in its step the state is, which a restart from this frame resumes.
    void write_exact(Variables& var, CheckpointStage stage=checkpoint_regular);
    void write_exact_error(const Variables& var);
    void average_fields(Variables& var);
    // A restart: holds the averaged fields of the frame bin, if it has all of them.
    void read_averages(HDF5Input& bin, const Variables& var);
    // A restart from step steps.
    void resume_at(int steps) { awaits_window_ = average_interval > 1 && steps % average_interval != 0; }
    // Whether this mesh check ends a full window, past a restart between mesh checks.
    bool has_full_window() const { return !awaits_window_; }
    int last_frame_step() const { return last_frame_step_; }
    // The held averages of step, which a remesh carries to its new mesh; null if none.
    AveragedFields* held_averages(int step) { return held_step_ == step ? &held_ : nullptr; }
    // After a remesh that does not carry them: the held averages are of the old mesh.
    void drop_held_averages() { held_step_ = -1; }
    // The running peak with one more sample folded in, for the manifest's end record.
    double update_peak_rss_gib();
    // The element-scale pressure checkerboard of the last .compaction row (0 before the first one).
    double cf_cb_rms() const { return cf_cb_rms_; }

};

// "<modelname>.<kind>.NNNNNN.vtkhdf": kind is "save" for a frame, "marker" for its marker file.
std::string frame_filename(const std::string& modelname, const char *kind, int frame);


#endif
