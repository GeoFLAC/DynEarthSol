#!/bin/bash
# Run make with one job per core. If it fails, run make again without -j: that stops
# at the first error and puts it at the end of the log. The step fails even if the
# second make passes, as the build is then broken with -j only.
# usage: make-parallel.sh <make arguments...>
make -j"$(nproc)" "$@" && exit
echo "make -j$(nproc) failed; make without -j shows the first error:"
make "$@" && echo "make passes without -j: a dependency is missing in the Makefile, or the runner ran out of memory"
exit 1
