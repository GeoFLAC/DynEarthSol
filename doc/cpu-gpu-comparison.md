# Exact comparison of CPU and GPU runs

A CPU and a GPU build give results that differ in the last digits: the compilers form fused multiply-adds (FMA),
divide and sum in their own ways, and each math library rounds `exp()` or `sin()` differently. In a model with
yielding or remeshing such differences grow, and a real error looks the same. With `nofma=1` both builds
round alike, so any difference is an error.

`nofma=1` is a slower build for debugging. Without it nothing changes. It

- turns off FMA, and asks for IEEE division and for sums in the order of the source;
- takes the elementary functions from `portable_math.hpp`, else they are those of `std::`;
- adds the water balances on one host thread (`sums_in_parallel()` in `mpi_acc.hpp`);
- searches nearest neighbors with the kd-tree also in a GPU build (`KNN_ON_GPU` in `mpi_acc.hpp`).

## Compare

Build both executables with `nofma=1`. Store the CPU run as the reference, then compare the GPU run with it:

```sh
make ndims=2 nofma=1
make ndims=2 openacc=1 nofma=1
cd benchmarks-cores
make set NDIMS=2 CASE=test-tiny.cfg
make cmp NDIMS=2 CASE=test-tiny.cfg ACC=1 FRAME=--all
```

For runs of your own: `python3 benchmarks-cores/compare.py <old>/<modelname> <new>/<modelname> --all`.
`--all` compares every number of every frame, checkpoint and marker file. It names each file with a
difference, and for the first one in time all datasets that differ, the largest first. NaN and Inf count as
differences, also the same ones in both runs. The comparison of one frame, without `--all`, reads some fields
only and accepts differences below 1e-8.

## Limits

- The water balances of MPI runs are rounded sums, whose last digits depend on the number of ranks.
- Make both runs on one host. MMG built with another compiler can make another mesh.
- `nofma=1` refuses `opt=3`, which compiles with `-ffast-math`.
- Tested with nvc++ 25.7 and 26.5 on x86 without AVX-512 (`-tp=znver3`), and with 26.9 on ARM (Grace). If nvc++ fails
  for the CPU of another x86 host, build with `NVHPC_HOST_TARGET=x86-64-v3` after `make clean`.

## Rules for new code

- Call `portable::exp()`, `portable::log()` and the like, not those of `std::`.
- Do not sum doubles with `reduction(+:x)`: the order depends on the threads. Use `add_terms()`, or sum integers.
  A term may be the sum over a fixed block of `sum_block()` consecutive nodes or elements.
  A minimum, a maximum and the sum over the patch of one node are safe.
