#!/bin/bash
# Parse DES's own sources in 2D and 3D, for what the C++17 build does not show.
# usage: parse-check.sh c++20|acc <make args...>   (run from the repository root,
# after a build with the same args, which makes MMG's headers)
#
#   c++20  as C++20: fails on an error, or on a C++20 deprecation in DES's files.
#   acc    with -DACC, so that the code inside `#ifdef ACC` gets the host
#          compiler's checks too: nvc++ takes no warning flags, and a
#          variable-length array there passes the OpenACC build.
#
# A parse does not find an OpenMP data-sharing violation: that needs a build.
set -euo pipefail

mode=$1
shift
# The OpenACC code uses CUDA's float3; knn_bvh.hpp defines it for other compilers.
knn="knn-bvh/include"
test -f $knn/knn_bvh.hpp || { echo "no $knn/knn_bvh.hpp: check out the knn-bvh submodule"; exit 1; }
# Vendored code carries its own license and is not fixed here.
vendored='^(/|(\./)?(3x3-C|tetgen|triangle|nanoflann|knn-bvh|mmg|third_party)/)'

for nd in 2 3; do
    config=$(make -s ndims=$nd "$@" config)
    cxx=$(sed -n 's/^compiler  *//p' <<< "$config")
    flags=$(sed -n 's/^CXXFLAGS  *//p' <<< "$config")
    database=$(make -pn ndims=$nd "$@" 2>/dev/null || true)
    srcs=$(awk '/^SRCS = / { sub(/^SRCS = /, ""); print; exit }' <<< "$database")
    if [ -z "$cxx" ] || [ -z "$srcs" ] || [[ "$flags" != *-std=c++17* ]]; then
        echo "no compiler, SRCS or -std=c++17 from make: update this script"; exit 1
    fi
    case $mode in
        # -Wall leaves out the deprecated-copy warnings, so they are added here.
        c++20) flags="${flags//-std=c++17/-std=c++20} -Wdeprecated -Wdeprecated-copy -Wdeprecated-copy-dtor" ;;
        acc) flags="$flags -DACC -I$knn -include knn_bvh.hpp" ;;
        *) echo "unknown mode $mode"; exit 1 ;;
    esac

    # One log per source: the compilers run side by side.
    logs=$(mktemp -d)
    printf '%s\n' $srcs | xargs -P "$(nproc)" -I{} \
        sh -c "$cxx $flags -fsyntax-only {} > $logs/\$(basename {}).log 2>&1" \
        || { cat "$logs"/*.log; echo "${nd}D: does not parse ($mode)"; exit 1; }
    if [ "$mode" = c++20 ]; then
        found=$(cat "$logs"/*.log | grep -E '^[^ :]+\.(cxx|hpp|cpp|c|h):[0-9]+:[0-9]+: warning:' \
                | grep -v -E "$vendored" | grep -i -E 'deprecat|c\+\+20|reversed' | sort -u || true)
        if [ -n "$found" ]; then
            echo "C++20 deprecations in DES's own code (${nd}D):"
            echo "$found"
            exit 1
        fi
    fi
    echo "${nd}D: $(wc -w <<< "$srcs") sources parse with $cxx ($mode)"
done
