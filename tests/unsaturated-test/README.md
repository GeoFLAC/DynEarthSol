# Unsaturated header backend check

`unsaturated.hpp` is header-only, so this check builds it alone; nothing is
linked from the production tree. Each routine runs serially on the host and
again inside a parallel loop (OpenACC on the device, or OpenMP), and the
two results are compared.

Run from this directory:

```sh
make check backend=serial
OMP_NUM_THREADS=4 make check backend=omp
make check backend=asan
make check backend=acc              # NVHPC and a GPU
make check backend=acc nofma=1      # the debug build with the bits of a CPU
```

`GPU_CC` defaults to the detected device, with a fallback of 80, and can be
overridden. The accelerator flags are the production `openacc=1` ones.

Checks:

| Check | Pass criterion |
| --- | --- |
| Se, dSe/dp, S, kr and equivalent pore pressure for 5 laws over 11 decades of suction | host/parallel relative difference <= 1e-12 above the underflow floor |
| Saturated patches, 2e5 nodes | parallel result bit-identical to `p + dm/hmass`, the existing update |
| Unsaturated single-law and mixed-material patches (one law on the saturated model), 2e5 nodes each | content residual <= 1e-15, no invalid flag, pressure host/parallel difference <= 1e-9 relative |
| Nonfinite pressure, infinite increment and zero storage | `invalid` set |

Also reported: throughput in ns/node for each node class. On the
accelerator this includes host-device transfers. Its purpose is to show the
cost spread between saturated nodes (the fast path) and unsaturated nodes
(about 3 Newton steps each).

The OpenACC check runs on a single H100. `-Minfo=accel` identifies both
offloaded loops and the device routines in `unsaturated.hpp`.
