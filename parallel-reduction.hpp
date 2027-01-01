#pragma once
#include <algorithm>

// NVHPC 25.7 lowers OpenACC reductions to shared-memory reads without
// warp synchronization. Use device atomics on shared results. Host loops
// still combine thread-private values through their OpenMP reductions.
#if defined(ACC) && defined(__CUDACC__)
__device__ void gpu_minimum(double *p, double x);
__device__ void gpu_maximum(double *p, double x);
__device__ void gpu_first(int *p, int x);
__device__ void gpu_count(int *p, int x);
__device__ void gpu_flags(int *p, int x);
#pragma acc routine seq bind(gpu_minimum)
#endif
static inline void reduce_minimum(double *p, double x) { *p = std::min(*p,x); }
#if defined(ACC) && defined(__CUDACC__)
#pragma acc routine seq bind(gpu_maximum)
#endif
static inline void reduce_maximum(double *p, double x) { *p = std::max(*p,x); }
#if defined(ACC) && defined(__CUDACC__)
#pragma acc routine seq bind(gpu_first)
#endif
static inline void reduce_first(int *p, int x) { *p = std::min(*p,x); }
#if defined(ACC) && defined(__CUDACC__)
#pragma acc routine seq bind(gpu_count)
#endif
static inline void reduce_count(int *p, int x) { *p += x; }
#if defined(ACC) && defined(__CUDACC__)
#pragma acc routine seq bind(gpu_flags)
#endif
static inline void reduce_flags(int *p, int x) { *p |= x; }
