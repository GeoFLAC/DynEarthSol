#ifndef DYNEARTHSOL3D_PROFILE_RANGE_HPP
#define DYNEARTHSOL3D_PROFILE_RANGE_HPP

// Named NVTX ranges for Nsight Systems in nprof builds. PROFILE_RANGE(name) opens a range that
// ends with the enclosing scope, at every return; PROFILE_RANGE_DETAIL(name) does the same in
// nprof=2 builds only. Without nprof both expand to nothing. Host code only: not inside an
// OpenACC compute region.

#ifdef NPROF
#include <nvtx3/nvToolsExt.h>

struct ProfileRange {
    explicit ProfileRange(const char* name) { nvtxRangePush(name); }
    ~ProfileRange() { nvtxRangePop(); }
    ProfileRange(const ProfileRange&) = delete;
    ProfileRange& operator=(const ProfileRange&) = delete;
};

#define PROFILE_RANGE_JOIN2(a, b) a##b
#define PROFILE_RANGE_JOIN(a, b) PROFILE_RANGE_JOIN2(a, b)
#define PROFILE_RANGE(name) ProfileRange PROFILE_RANGE_JOIN(profile_range_, __LINE__)(name)
#else
#define PROFILE_RANGE(name) ((void)0)
#endif

#ifdef NPROF_DETAIL
#define PROFILE_RANGE_DETAIL(name) PROFILE_RANGE(name)
#else
#define PROFILE_RANGE_DETAIL(name) ((void)0)
#endif

#endif
