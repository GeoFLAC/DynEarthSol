#!/bin/bash
# nvc++ 26.5 can emit an OpenACC data clause whose host address it never loads:
# when an `acc routine seq` function inlined into a compute region dereferences
# a pointer parameter under `if (p)`, and the call passes a null constant (a
# `= nullptr` default or a literal nullptr). The build succeeds; on a GPU the
# runtime faults at the region's launch and the run hangs. This finds such
# clauses without a GPU: a call to __pgi_uacc_dataonb with no write to %rcx (its
# host-address argument) since the previous call. x86-64 only.
#
# A reproducer, built here with the same flags, must show exactly one such
# clause. If it shows none, this nvc++ either fixed the bug or emits other code,
# and the check can no longer find it: compare the reproducer's disassembly.
# usage: nvhpc-hostptr-scan.sh <GPU_CC> <binary...>   (nvc++ on PATH)
set -euo pipefail

cc=$1; shift
[ $# -gt 0 ] || { echo "usage: $0 <GPU_CC> <binary...>"; exit 2; }

scan() {  # prints each clause with no host address, then "<clauses> <without>"
    objdump -d --no-show-raw-insn -C "$1" | awk '
        /^[0-9a-f]+ <.*>:$/ { fn = $0; sub(/^[0-9a-f]+ </, "", fn); sub(/>:$/, "", fn); rcx = ""; next }
        /call/ {
            if ($0 ~ /<__pgi_uacc_dataonb@plt>/) {
                n++
                if (rcx == "") { u++; at = $1; sub(/:$/, "", at); print "  no host address: call at " at " in " substr(fn, 1, 140) }
            }
            rcx = ""; next
        }
        /,%rcx$|,%ecx$/ { rcx = $0 }
        END { printf "%d %d\n", n, u }'
}

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cat > "$work/repro.cxx" <<'EOF'
#include <cstdio>
#include <vector>

#pragma acc routine seq
inline double f(double x, double *out = nullptr)
{
    if (out) *out = 2 * x;
    return x * x;
}

void kernel(int n, const std::vector<double> &a, std::vector<double> &b)
{
    #pragma acc parallel loop
    for (int i = 0; i < n; ++i)
        b[i] = f(a[i]);
}

int main()
{
    std::vector<double> a(1000, 3), b(1000);
    kernel(1000, a, b);
    std::printf("b[7] = %g\n", b[7]);
    return b[7] == 9 ? 0 : 1;
}
EOF
nvc++ -std=c++17 -O2 -acc=gpu -gpu="cc$cc,mem:managed" -fopenmp "$work/repro.cxx" -o "$work/repro"
read -r n u <<< "$(scan "$work/repro" | tail -1)"
echo "reproducer: $n data clauses, $u with no host address (expected 1)"
if [ "$u" != 1 ]; then
    echo "The reproducer no longer shows the clause, so this check cannot find it either."
    echo "If this nvc++ fixed the bug, the noinline wrappers in hydraulics.cxx can go."
    exit 1
fi

status=0 found=0
for b in "$@"; do
    out=$(scan "$b")
    read -r n u <<< "$(tail -1 <<< "$out")"
    echo "$b: $n data clauses, $u with no host address"
    # A DES GPU binary has hundreds; none means the scan no longer sees them.
    if [ "$n" = 0 ]; then
        echo "$b: no data clauses found; is it a GPU build, and does nvc++ still call __pgi_uacc_dataonb?"
        status=1
    elif [ "$u" != 0 ]; then
        sed '$d' <<< "$out"
        status=1 found=1
    fi
done
if [ $found != 0 ]; then
    echo "A compute region calls an inlined acc routine that dereferences a pointer"
    echo "argument the call passes as a null constant. Pass a real pointer, or call the"
    echo "routine through a noinline wrapper, as pressure_step() in hydraulics.cxx does."
fi
exit $status
