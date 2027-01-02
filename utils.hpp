#ifndef DYNEARTHSOL3D_UTILS_HPP
#define DYNEARTHSOL3D_UTILS_HPP

#include "parameters.hpp"
#include "exit_codes.hpp"
#include <algorithm>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#include <utility>
#include <cfloat>
#include <math.h>
#include <iomanip>
#include <iterator>
#if defined(_WIN32)
#include <windows.h>
#else
#include <time.h>
#endif



// Terminate with `code`, naming the category so the number never has to be looked up.
// One-argument form where the site already printed its diagnostic. [[noreturn]] is what
// keeps -Wreturn-type and -Wsometimes-uninitialized alive across the call sites.
//
// Defined in utils.cxx, not inline: this header also carries binary_search_index() with an
// `acc routine seq`, and where device code calls that routine nvc++ walks the header's
// statics and gives die() a device version too, which its std::cerr cannot support
// (NVC++-W-1053). A declaration alone leaves nothing to promote.
[[noreturn]] void die(ExitCode code);
[[noreturn]] void die(ExitCode code, const char* msg);
// die(code) after the site printed its diagnostic. msg, that text or a short form of it, goes only
// to the failure record.
[[noreturn]] void die_printed(ExitCode code, const std::string& msg);

// What die() calls once, before it stops the run; msg is empty if there is none. It must not call
// die().
using FailureRecorder = std::function<void(ExitCode code, const std::string& msg)>;
void set_failure_recorder(FailureRecorder recorder);
// "user input", "I/O", ...: the meaning of the first digit of an exit code.
const char* exit_category(int code);

// Print "Error: ", args and a newline to std::cerr, then die(code). For example:
//   die_error(EXIT_CONFIG_VALUE, "mesh.resolution = ", d, " is not positive.");
// A template, so nvc++ builds it only where host code calls it (see die() above).
template <typename... Args>
[[noreturn]] void die_error(ExitCode code, const Args&... args)
{
    std::ostringstream msg;
    (msg << ... << args);
    std::cerr << "Error: " << msg.str() << '\n';
    die_printed(code, msg.str());
}

// For a failure that every MPI rank reaches together: rank zero reports it and stops the
// run, the other ranks wait for that, so the report appears once and no other rank's
// abort cuts it short. The same as die() without MPI. Use it only where every rank takes
// the same branch, or a rank that never gets here leaves the others waiting.
[[noreturn]] void die_together(ExitCode code, const char* msg = nullptr);


// The signals that end a run after a step.
struct StopSignal { int number; const char* name; };
constexpr StopSignal stop_signals[] = {{SIGTERM, "SIGTERM"}, {SIGINT, "SIGINT"}, {SIGUSR1, "SIGUSR1"}};

// Holds SIGTERM and SIGINT back from the calling thread, or lets them and those that waited
// through. A new thread inherits this from the thread that starts it.
void hold_stop_signals(bool on);

// Keeps the actions of SIGTERM and SIGINT over a call of a library that sets its own: MMG's is an
// exit, METIS's makes the call fail. A signal in the call waits until its end. Every thread holds
// the signals back, as the system gives one to any thread that does not; those of MPI and the GPU
// do so from their start.
class KeepStopSignals
{
    struct sigaction term, interrupt;

public:
    KeepStopSignals();
    ~KeepStopSignals();
    KeepStopSignals(const KeepStopSignals&) = delete;
    KeepStopSignals& operator=(const KeepStopSignals&) = delete;
};

// Replace the object that p points to by a new T(args...), for example
//   renew(var.mass, var.nnode);
// The new object is built before the old one is deleted, so if the allocation throws, p still
// points to the old object.
template <typename T, typename... Args>
void renew(T*& p, Args&&... args)
{
    T* fresh = new T(std::forward<Args>(args)...);
    delete p;
    p = fresh;
}


static void print(std::ostream& os, const double& x)
{
  os << x;
}


static void print(std::ostream& os, const int& x)
{
  os << x;
}


static void print(std::ostream& os, const std::size_t& x)
{
  os << x;
}


template <typename T1, typename T2>
void print(std::ostream& os, const std::pair<T1,T2>& x)
{
    os << x.first << ':' << x.second;
}


template <typename T>
void print(std::ostream& os, const T& A, std::size_t size)
{
  os << "[";
  for (std::size_t i = 0; i != size; ++i) {
    print(os, A[i]);
    if (i+1 != size)
      os << ", ";
  }
  os << "]";
}


template <typename Array>
void print(std::ostream& os, const Array& A)
{
  typename Array::const_iterator i;
  os << "[";
  for (i = A.begin(); i != A.end(); ++i) {
    print(os, *i);
    os << ", ";
  }
  os << "]";
}

#pragma acc routine seq
static double pow_1_5(const double x) {
    return x * sqrt(x);
}

#pragma acc routine seq
static double pow_2(const double x) {
    return x * x;
}

#pragma acc routine seq
template <typename T>
static double trace(T s)
{
#ifdef THREED
    return s[0] + s[1] + s[2];
#else
    return s[0] + s[1];
#endif
}

// Mean normal stress, tension positive. In plane strain, syy is the out-of-plane stress.
#pragma acc routine seq
template <typename T>
static double mean_normal_stress(T s, const double* syy)
{
    return syy ? (trace(s) + *syy) / 3 : trace(s) / NDIMS;
}

template <typename T>
static double second_invariant2(T t)
{
#ifdef THREED
    double a = (t[0] + t[1] + t[2]) / 3;
    return ( 0.5 * ((t[0]-a)*(t[0]-a) + (t[1]-a)*(t[1]-a) + (t[2]-a)*(t[2]-a))
             + t[3]*t[3] + t[4]*t[4] + t[5]*t[5] );
#else
    return 0.25*(t[0]-t[1])*(t[0]-t[1]) + t[2]*t[2];
#endif
}

// Plane-strain tensor invariant including the stored out-of-plane stress.
#pragma acc routine seq
template <typename T>
static double second_invariant2(T t, double syy)
{
#ifdef THREED
    return second_invariant2(t);
#else
    const double mean = (t[0] + t[1] + syy)/3;
    return 0.5*((t[0]-mean)*(t[0]-mean) + (t[1]-mean)*(t[1]-mean) +
                (syy-mean)*(syy-mean)) + t[2]*t[2];
#endif
}

template <typename T>
static double second_invariant(T t)
{
    /* second invariant of the deviatoric part of tensor t
     * defined as: td = deviatoric(t); sqrt( td(i,j) * td(i,j) / 2)
     */
    return std::sqrt(second_invariant2(t));
}


#pragma acc routine seq
static inline int binary_search_index(const int* arr, int size, int target) {
    int low = 0, high = size - 1;
    while (low <= high) {
        int mid = low + (high - low) / 2;
        if (arr[mid] == target) return mid;
        if (arr[mid] < target) low = mid + 1;
        else high = mid - 1;
    }
    return -1;
}


// The material with the most markers in an element (one entry of elemmarkers); the lowest
// index on a tie.
template<class Weight>
static inline int dominant_material(const std::vector<Weight>& markers)
{
    return static_cast<int>(std::distance(markers.begin(),
                                          std::max_element(markers.begin(), markers.end())));
}

static inline int dominant_material(const Variables &var, int e)
{
    return var.material_fractions ? dominant_material((*var.material_fractions)[e])
                                  : dominant_material((*var.elemmarkers)[e]);
}


static int findNearestNeighbourIndex( double x_new, const double_vec& x )
{
    /* find nearest neighbour index for interpolation
     * x vector only can be ascending
     */
    double dist = DBL_MAX;
    int idx = -1;
    for (size_t i = 0; i < x.size(); ++i ) {
        double newDist = x_new - x[i];
        if ( newDist >= 0 && newDist <= dist ) {
            dist = newDist;
            idx = i;
        }
    }

    return idx;
}


static double interp1(const double_vec& x, const double_vec& y, double x_new, int idx)
{
    double slope = 0;

    if (idx < 0)
        idx = 0;
    else if ( idx < static_cast<int>(x.size()-1) )
        slope = (y[idx+1] - y[idx]) / (x[idx+1] - x[idx]);

    return slope * (x_new-x[idx]) + y[idx];
}

static double interp1(const double_vec& x, const double_vec& y, double x_new)
{
    return interp1(x, y, x_new, findNearestNeighbourIndex(x_new, x));
}

// A repeated time uses its last ratio. The left limit uses its first ratio.
// Time is measured from origin in the same units as the knots.
template <bool divide_first = false>
static double period_value(const double_vec& times, const double_vec& ratios,
                           double time, bool left_limit = false, double origin = 0)
{
    if (times.empty()) return 1.0;
    const auto next = left_limit
        ? std::lower_bound(times.begin(), times.end(), time,
                           [origin](double knot, double t) { return knot - origin < t; })
        : std::upper_bound(times.begin(), times.end(), time,
                           [origin](double t, double knot) { return t < knot - origin; });
    if (next == times.begin()) return ratios.front();
    if (next == times.end()) return ratios.back();
    const int i = static_cast<int>(next - times.begin());
    if (left_limit && *next - origin == time) return ratios[i];
    const double elapsed = time - (times[i-1] - origin);
    if (elapsed == 0) return ratios[i-1];
    const double interval = times[i] - times[i-1];
    const double change = ratios[i] - ratios[i-1];
    if constexpr (divide_first)
        return (change / interval) * elapsed + ratios[i-1];
    return ratios[i-1] + change * elapsed / interval;
}

static int64_t get_nanoseconds() {
    #pragma acc wait

    #if defined(_WIN32)
    LARGE_INTEGER frequency, counter;
    QueryPerformanceFrequency(&frequency);
    QueryPerformanceCounter(&counter);
    return (int64_t)((double)counter.QuadPart / frequency.QuadPart * 1e9);
    #else
    timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (int64_t)ts.tv_sec * 1e9 + ts.tv_nsec;
    #endif
}

// Adds the time from its construction to the end of its scope to total, in nanoseconds; every
// return counts. Each reading drains the OpenACC queue (get_nanoseconds), so keep it out of
// inner loops.
class ScopedTimer {
public:
    explicit ScopedTimer(int64_t& total) : total_(total), before_(total), start_(get_nanoseconds()) {}
    ~ScopedTimer() { total_ = (exclusive_ ? before_ : total_) + (get_nanoseconds() - start_); }
    ScopedTimer(const ScopedTimer&) = delete;
    ScopedTimer& operator=(const ScopedTimer&) = delete;

    // The scope's time replaces, instead of adding to, what timers of the same total inside it
    // added: an MPI op that runs the timed function on rank zero's mesh counts once.
    void exclusive() { exclusive_ = true; }

private:
    int64_t& total_;
    const int64_t before_;
    const int64_t start_;
    bool exclusive_ = false;
};

static void print_time_ns(const int64_t duration) {
    int hours = duration / (int64_t)3600000000000;
    int minutes = (duration % (int64_t)3600000000000) / (int64_t)60000000000;
    double seconds = (duration % (int64_t)60000000000) / 1e9;
    std::cout << std::setw(3) << std::setfill('0') << hours << ":"
    << std::setw(2) << std::setfill('0') << minutes << ":"
    << std::setw(9) << std::fixed << std::setprecision(6) << std::setfill('0') << seconds;
}


static void check_nan(const Variables& var, const char* func_name = nullptr) {
    PROFILE_RANGE(__FUNCTION__);
    // Count NaNs per field and report one summary line -- a blow-up can hold
    // 1e5+ NaN values, so printing each one floods the screen.
    int n_volume = 0, n_dpressure = 0, n_viscosity = 0, n_stress = 0;
    int n_temperature = 0, n_tmass = 0, n_force = 0, n_vel = 0, n_coord = 0;
    int first_elem = var.nelem, first_node = var.nnode;

#ifndef ACC
    #pragma omp parallel default(none) shared(var) \
        reduction(+: n_volume, n_dpressure, n_viscosity, n_stress) \
        reduction(+: n_temperature, n_tmass, n_force, n_vel, n_coord) \
        reduction(min: first_elem, first_node)
#endif
    {
#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector \
            reduction(+: n_volume, n_dpressure, n_viscosity, n_stress) \
            reduction(min: first_elem)
        for (int e=0; e<var.nelem; e++) {
            int nvol = std::isnan((*var.volume)[e]);
            int ndp = std::isnan((*var.dpressure)[e]);
            int nvis = std::isnan((*var.viscosity)[e]);
            int nstr = 0;
            for (int i=0; i<NSTR; i++)
                nstr += std::isnan((*var.stress)[e][i]);

            n_volume += nvol;
            n_dpressure += ndp;
            n_viscosity += nvis;
            n_stress += nstr;
            if (nvol + ndp + nvis + nstr > 0)
                first_elem = std::min(first_elem, e);
        }

#ifndef ACC
        #pragma omp for
#endif
        #pragma acc parallel loop if(des_acc_offload_enabled()) gang vector \
            reduction(+: n_temperature, n_tmass, n_force, n_vel, n_coord) \
            reduction(min: first_node)
        for (int n=0; n<var.nnode; n++) {
            int ntemp = std::isnan((*var.temperature)[n]);
            int ntm = std::isnan((*var.tmass)[n]);
            int nfo = 0, nv = 0, nco = 0;
            for (int i=0; i<NDIMS; i++) {
                nfo += std::isnan((*var.force)[n][i]);
                nv += std::isnan((*var.vel)[n][i]);
                nco += std::isnan((*var.coord)[n][i]);
            }

            n_temperature += ntemp;
            n_tmass += ntm;
            n_force += nfo;
            n_vel += nv;
            n_coord += nco;
            if (ntemp + ntm + nfo + nv + nco > 0)
                first_node = std::min(first_node, n);
        }
    }

    int total = n_volume + n_dpressure + n_viscosity + n_stress
              + n_temperature + n_tmass + n_force + n_vel + n_coord;
    if (total > 0) {
        const char* names[] = {"volume", "dpressure", "viscosity", "stress",
                               "temperature", "tmass", "force", "vel", "coord"};
        const int counts[] = {n_volume, n_dpressure, n_viscosity, n_stress,
                              n_temperature, n_tmass, n_force, n_vel, n_coord};
        std::ostringstream msg;
        msg << total << " NaN values";
        if (func_name)
            msg << " in " << func_name;
        msg << " --";
        for (std::size_t i=0; i<std::size(counts); i++)
            if (counts[i] > 0)
                msg << ' ' << names[i] << '=' << counts[i];
        if (first_elem < var.nelem)
            msg << " (first elem " << first_elem << ")";
        if (first_node < var.nnode)
            msg << " (first node " << first_node << ")";
        die_error(EXIT_RUNTIME_NAN, msg.str());
    }
}

// A sum of doubles that is exact, so that it does not depend on the order of its terms: a rounded sum does,
// and threads, the threads of a GPU and MPI ranks each add in an order of their own. It adds the bits of each
// term to a number with 32-bit digits, which 64-bit integers hold, and rounds only at the end,
// to within one unit in the last place.
// add_terms() sums an array on all threads or on the GPU; MpiSimulation::sum() adds the ranks.
struct ReproducibleSum {
    // Digit d counts units of 2^(32*d-1152), so that every finite double fits.
    static constexpr int digits = 70;
    static constexpr std::int64_t not_finite = std::int64_t(1) << 40;   // in the last digit, else 0 or -1
    static constexpr int max_additions = 900;   // each adds less than 2^53 to a digit, which holds 1024 of them
    std::int64_t digit[digits] = {};
    int additions = 0;   // since the last carry

    ReproducibleSum(double x = 0) { *this += x; }

    // The part of x in its lowest digit and in the one after it. Returns the lowest digit, -1 if x is not finite.
    #pragma acc routine seq
    static int split(double x, std::int64_t &low, std::int64_t &high)
    {
        std::uint64_t bits;
        std::memcpy(&bits, &x, sizeof bits);
        const int exponent = bits >> 52 & 0x7ff;
        const std::uint64_t mantissa = (bits & 0xfffffffffffffULL) | (exponent ? 1ULL << 52 : 0);
        const int position = std::max(exponent, 1) - 1075 + 1152, shift = position%32;
        const std::uint64_t first = (mantissa & 0xffffffffULL) << shift, second = (mantissa >> 32) << shift;
        const std::int64_t sign = bits >> 63 ? -1 : 1;
        low = sign*std::int64_t(first & 0xffffffffULL);
        high = sign*std::int64_t((first >> 32) + second);
        return exponent == 0x7ff ? -1 : position/32;
    }

    ReproducibleSum& operator+=(double x)
    {
        if (x == 0) return *this;
        std::int64_t low, high;
        const int d = split(x, low, high);
        if (d < 0) {
            digit[digits-1] = not_finite;
            return *this;
        }
        digit[d] += low;
        digit[d+1] += high;
        if (++additions >= max_additions) carry();
        return *this;
    }

    ReproducibleSum& operator+=(const ReproducibleSum& other)
    {
        if (additions + other.additions >= max_additions) carry();
        for (int d = 0; d < digits; ++d) digit[d] += other.digit[d];
        additions += other.additions + 1;
        return *this;
    }

    // Bring every digit but the last into [0, 2^32).
    void carry()
    {
        for (int d = 0; d+1 < digits; ++d) {
            const std::int64_t excess = digit[d] >> 32;
            digit[d] -= excess*(std::int64_t(1) << 32);
            digit[d+1] += excess;
        }
        additions = 0;
    }

    operator double() const
    {
        ReproducibleSum sum = *this;
        sum.carry();
        if (std::abs(sum.digit[digits-1]) > not_finite/2) return std::numeric_limits<double>::quiet_NaN();
        const bool negative = sum.digit[digits-1] < 0;
        if (negative) {
            for (std::int64_t& value : sum.digit) value = -value;
            sum.carry();
        }
        double value = 0;
        for (int d = digits-1; d >= 0; --d)
            if (sum.digit[d] != 0) value += std::ldexp(double(sum.digit[d]), 32*d-1152);
        return negative ? -value : value;
    }
};

// Add terms[s*count] to terms[s*count+count-1] to sum[s], for each of the sums. Kernels that write the terms
// can still be queued.
void add_terms(ReproducibleSum* sum, int sums, const double* terms, int count);

// Storing a term for each node or element costs a few percent of a PT iteration. So a loop in every step
// may store one rounded sum for each block of sum_block(count) consecutive nodes or elements instead: a
// block is the same for any number of threads. It is not for MPI ranks, and a compiler may order the
// additions in a block in its own way, so MPI, GPU and nofma=1 builds store every term.
// At least 32 terms: blocks of 512 left some of 8 threads idle with 7000 nodes. At most 4096 blocks: one
// thread adds those faster than 72 threads can merge their parts, and 144 threads still share them evenly.
constexpr int max_sum_blocks = 4096;
constexpr int sum_block(int count)
{
#if defined(USEMPI) || defined(ACC) || defined(PORTABLE_MATH)
    return 1;
#else
    return std::max(32, (count + max_sum_blocks - 1)/max_sum_blocks);
#endif
}
constexpr int sum_blocks(int count) { return (count + sum_block(count) - 1)/sum_block(count); }

static std::string format_with_commas(unsigned long value) {
    std::string s = std::to_string(value);

    int insert_position = s.length() - 3;
    while (insert_position > 0) {
        s.insert(insert_position, ",");
        insert_position -= 3;
    }
    return s;
}

#endif // DYNEARTHSOL3D_UTILS_HPP
