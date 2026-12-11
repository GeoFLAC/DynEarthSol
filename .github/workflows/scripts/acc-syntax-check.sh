#!/bin/bash
# Parse DES's sources with -DACC and the host compiler, so that the code inside
# `#ifdef ACC` gets its checks too: nvc++ takes no warning flags, and a
# variable-length array there passes the OpenACC build.
# usage: acc-syntax-check.sh <make args...>   (run from the repository root, after
# a build with the same args, which makes MMG's headers)
set -euo pipefail

# The OpenACC code uses CUDA's float3; knn_bvh.hpp defines it for other compilers.
knn=knn-bvh/include
test -f $knn/knn_bvh.hpp || { echo "no $knn/knn_bvh.hpp: check out the knn-bvh submodule"; exit 1; }

for nd in 2 3; do
    config=$(make -s ndims=$nd "$@" config)
    cxx=$(sed -n 's/^compiler  *//p' <<< "$config")
    flags=$(sed -n 's/^CXXFLAGS  *//p' <<< "$config")
    database=$(make -pn ndims=$nd "$@" 2>/dev/null || true)
    srcs=$(awk '/^SRCS = / { sub(/^SRCS = /, ""); print; exit }' <<< "$database")
    if [ -z "$cxx" ] || [ -z "$flags" ] || [ -z "$srcs" ]; then
        echo "no compiler, CXXFLAGS or SRCS from make: update this script"; exit 1
    fi
    for f in $srcs; do
        $cxx $flags -DACC -I$knn -include knn_bvh.hpp -fsyntax-only $f
    done
    echo "${nd}D: $(wc -w <<< "$srcs") sources parse with -DACC"
done
