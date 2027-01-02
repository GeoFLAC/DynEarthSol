#include <cstdlib>
#include <iostream>
#ifdef USEMPI
#include <mpi.h>
#endif

#include "utils.hpp"

namespace {

void abort_parallel_run(ExitCode code)
{
#ifdef USEMPI
    int initialized = 0, finalized = 0;
    MPI_Initialized(&initialized);
    if (initialized) MPI_Finalized(&finalized);
    // A worker may be waiting for the next force call when rank zero fails in MMG or I/O.
    if (initialized && !finalized && code != EXIT_OK) MPI_Abort(MPI_COMM_WORLD, code);
#endif
}

// Global, as die() is called all over the code without the state of the run.
FailureRecorder failure_recorder;

// Threads can fail together: the first one records, and the others wait until the record is
// complete, as their exit would cut it short.
[[noreturn]] void record_and_exit(ExitCode code, const std::string& msg)
{
    #pragma omp critical(des_record_failure)
    {
        FailureRecorder recorder;
        recorder.swap(failure_recorder);
        if (recorder) recorder(code, msg);
    }
    abort_parallel_run(code);
    std::exit(code);
}

} // namespace

const char* exit_category(int code)
{
    switch (code / 10) {
    case 0: return "normal exit";
    case 1: return "user input";
    case 2: return "I/O";
    case 3: return "unsupported in this build";
    case 4: return "mesh generation";
    case 5: return "runtime";
    case 6: return "internal error";
    case 7: return "stopped early";
    default: return "unknown";
    }
}

void set_failure_recorder(FailureRecorder recorder)
{
    failure_recorder = std::move(recorder);
}

void die(ExitCode code)
{
    die_printed(code, "");
}

void die_printed(ExitCode code, const std::string& msg)
{
    std::cerr << "[DES exit " << int(code) << "] " << exit_category(code) << '\n';
    record_and_exit(code, msg);
}

void die(ExitCode code, const char* msg)
{
    std::cerr << "[DES exit " << int(code) << "] " << exit_category(code)
              << ": " << msg << '\n';
    record_and_exit(code, msg);
}

void hold_stop_signals(bool on)
{
    sigset_t held;
    sigemptyset(&held);
    sigaddset(&held, SIGTERM);
    sigaddset(&held, SIGINT);
    pthread_sigmask(on ? SIG_BLOCK : SIG_UNBLOCK, &held, nullptr);
}

KeepStopSignals::KeepStopSignals()
{
    #pragma omp parallel default(none)
    hold_stop_signals(true);
    sigaction(SIGTERM, nullptr, &term);
    sigaction(SIGINT, nullptr, &interrupt);
}

KeepStopSignals::~KeepStopSignals()
{
    sigaction(SIGTERM, &term, nullptr);
    sigaction(SIGINT, &interrupt, nullptr);
    #pragma omp parallel default(none)
    hold_stop_signals(false);
}

void die_together(ExitCode code, const char* msg)
{
#ifdef USEMPI
    int initialized = 0, finalized = 0;
    MPI_Initialized(&initialized);
    if (initialized) MPI_Finalized(&finalized);
    int rank = 0;
    if (initialized && !finalized) MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank != 0) {
        // Rank zero never enters this barrier: its MPI_Abort ends the wait.
        MPI_Barrier(MPI_COMM_WORLD);
        std::exit(code);
    }
#endif
    if (msg) die(code, msg);
    die(code);
}
