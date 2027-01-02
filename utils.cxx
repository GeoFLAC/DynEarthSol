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

#ifdef ACC
void add_terms(ReproducibleSum* sum, int sums, const double* terms, int count)
{
    constexpr int digits = ReproducibleSum::digits, max_sums = 16;
    constexpr int block = 512;   // terms below 2^53 cannot overflow its sums
    constexpr int window = 4;    // digits that one pass over a block adds up
    if (sums > max_sums) die(EXIT_INTERNAL_ASSERT, "Too many sums at once.");
    const int blocks = (count + block - 1)/block;
    std::int64_t total[max_sums*digits] = {};
    int not_finite = 0;
    #pragma acc parallel loop if(des_acc_offload_enabled()) gang collapse(2) vector_length(128) async \
        deviceptr(terms) copy(total, not_finite)
    for (int s = 0; s < sums; ++s)
        for (int b = 0; b < blocks; ++b) {
            const double* const term = terms + std::size_t(s)*count;
            const int begin = b*block, end = std::min(begin + block, count);
            int first = digits, last = -1, invalid = 0;   // the digits that these terms touch
            #pragma acc loop vector reduction(min:first) reduction(max:last) reduction(|:invalid)
            for (int i = begin; i < end; ++i) {
                if (term[i] == 0) continue;
                std::int64_t low, high;
                const int d = ReproducibleSum::split(term[i], low, high);
                if (d < 0) {
                    invalid |= 1;
                } else {
                    first = std::min(first, d);
                    last = std::max(last, d+1);
                }
            }
            if (invalid) {   // not a gang reduction: Racecheck reports the one that nvc++ 25.7 makes
                #pragma acc atomic update
                not_finite |= 1 << s;
            }
            #pragma acc loop seq
            for (int w = first; w <= last; w += window) {
                std::int64_t part0 = 0, part1 = 0, part2 = 0, part3 = 0;
                #pragma acc loop vector reduction(+:part0,part1,part2,part3)
                for (int i = begin; i < end; ++i) {
                    if (term[i] == 0) continue;
                    std::int64_t low, high;
                    const int d = ReproducibleSum::split(term[i], low, high) - w;
                    part0 += d == 0 ? low : d == -1 ? high : 0;
                    part1 += d == 1 ? low : d == 0 ? high : 0;
                    part2 += d == 2 ? low : d == 1 ? high : 0;
                    part3 += d == 3 ? low : d == 2 ? high : 0;
                }
                const std::int64_t part[window] = {part0, part1, part2, part3};
                #pragma acc loop seq
                for (int k = 0; k < window; ++k) {
                    if (part[k] == 0) continue;
                    // Integers: the order in which the blocks come does not matter.
                    const int at = s*digits + w + k;
                    #pragma acc atomic update
                    total[at] += part[k] & 0xffffffffLL;
                    #pragma acc atomic update
                    total[at+1] += part[k] >> 32;
                }
            }
        }
    #pragma acc wait
    for (int s = 0; s < sums; ++s) {
        sum[s].carry();
        for (int d = 0; d < digits; ++d) sum[s].digit[d] += total[s*digits + d];
        sum[s].carry();
        if (not_finite >> s & 1) sum[s] += std::numeric_limits<double>::quiet_NaN();
    }
}
#else
void add_terms(ReproducibleSum* sum, int sums, const double* terms, int count)
{
    #pragma omp parallel default(none) shared(sum) firstprivate(sums, terms, count) if(count > max_sum_blocks)
    {
        std::vector<ReproducibleSum> part(sums);
        for (int s = 0; s < sums; ++s) {
            #pragma omp for nowait
            for (int i = 0; i < count; ++i) part[s] += terms[std::size_t(s)*count + i];
        }
        #pragma omp critical
        for (int s = 0; s < sums; ++s) sum[s] += part[s];
    }
}
#endif
