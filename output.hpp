#ifndef DYNEARTHSOL3D_OUTPUT_HPP
#define DYNEARTHSOL3D_OUTPUT_HPP

#include "array2d.hpp"
#include "runtime_info.hpp"

class HDF5Output;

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
    int64_t run_time_ns;

    // stuffs for averging fields
    // Whether this run has opened an averaging window, on a step with steps % interval == 1.
    // A restart between mesh checks opens none until the next one: its frames before then hold
    // no averaged fields. Never for an interval of 1: a one-step window is the step's own field.
    bool window_opened_;
    double time0;
    array_t coord0;
    tensor_t strain0;
    tensor_t stress_avg;
    double_vec delta_plstrain_avg;

    void write_info(const Variables& var, double dt);
    // is_checkpoint: the frame holds the arrays a restart needs; false only for the frame
    // written at a fatal error.
    void _write(const Variables& var, bool is_checkpoint, bool disable_averaging=false,
                CheckpointStage stage=checkpoint_regular);
    void write_checkpoint_arrays(HDF5Output& bin, const Variables& var, CheckpointStage stage) const;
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
    // stage: where in its step the state is, which a restart from this frame resumes.
    void write_exact(Variables& var, CheckpointStage stage=checkpoint_regular);
    void write_exact_error(const Variables& var);
    void average_fields(Variables& var);
    // The running peak with one more sample folded in, for the manifest's end record.
    double update_peak_rss_gib();

};


#endif
