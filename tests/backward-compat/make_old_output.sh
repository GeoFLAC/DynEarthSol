#!/bin/bash
# Write the output of compat-2d.cfg from DES as it was at earlier merges to master, for
# check_backward_compat.py. Run it from the repository root, with the full history.
#
# usage: make_old_output.sh list REF          print the merges on REF to use, one per line:
#                                             <commit> <name> <build>...
#        make_old_output.sh make OUT < LIST   write OUT/<commit>/<name>-<build>[-instant|-markerfile]/
#
# list: the last five merges (a choice: it keeps the time short). A merge whose Makefile still
# has the hdf5 and usemmg knobs is built twice, default and hdf5=1 usemmg=1. The newest merge
# that has them stays in the list after it leaves the five, with also hdf5=1 usemmg=0 and hdf5=0
# usemmg=1, so that des-binary output and output without MMG stay covered.
#
# make: writes only the commits that OUT lacks and deletes those that LIST lacks, so OUT can come
# from a cache. An old commit's output changes only with compat-2d.cfg, this script and the
# compilers: a cache key needs those three.
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)

has_knobs() {
    local mk
    mk=$(git show "$1:Makefile")
    grep -q '^hdf5 *=' <<< "$mk" && grep -q '^usemmg *=' <<< "$mk"
}

list() {
    local ref=$1 merges fixed='' c pr name builds
    merges=$(git log "$ref" --first-parent --merges --format=%H -5)
    for c in $(git log "$ref" --first-parent --merges --format=%H); do
        if has_knobs "$c"; then fixed=$c; break; fi
    done
    [ -n "$fixed" ] || { echo "no merge on $ref has the hdf5 and usemmg knobs" >&2; exit 1; }
    for c in $(printf '%s\n' $merges "$fixed" | awk '!seen[$0]++'); do
        pr=$(git log -1 --format=%s "$c" | grep -oE '#[0-9]+' | head -1 | tr -d '#' || true)
        name=${pr:+pr$pr}
        name=${name:-$(git rev-parse --short "$c")}
        # hNmM = hdf5=N usemmg=M; in this order each build flips one knob of the last
        builds=default
        if [ "$c" = "$fixed" ]; then builds="default h0m1 h1m1 h1m0"
        elif has_knobs "$c"; then builds="default h1m1"; fi
        echo "$c $name $builds"
    done
}

# run EXE CFG DIR
run() {
    mkdir -p "$3"
    (cd "$3" && "$1" "$2" > run.log 2>&1) || { tail -20 "$3/run.log"; exit 1; }
}

# make_one COMMIT NAME DIR BUILD...: build COMMIT's variants in one tree and run each
make_one() {
    local commit=$1 name=$2 dir=$3 old b flags
    shift 3
    old=$(mktemp -d)/des
    git worktree add --quiet --detach "$old" "$commit"

    # A build that has sim.checkpoint_frame_interval checkpoints only every 10th frame by
    # default, so it gets 1; a later build checkpoints every frame and rejects the key.
    cp "$here/compat-2d.cfg" "$old/compat-old.cfg"
    if grep -q '"sim.checkpoint_frame_interval"' "$old/input.cxx"; then
        sed 's/^\[sim\]$/[sim]\ncheckpoint_frame_interval = 1/' \
            "$here/compat-2d.cfg" > "$old/compat-old.cfg"
        grep -q '^checkpoint_frame_interval = 1$' "$old/compat-old.cfg"
    fi
    # Without averaged output, to step 15, before the first quality check: elements of the weak
    # zone yield at that step, with MMG and without (a measured choice: after the first
    # remeshes, most steps have no yielding element). So the checkpoint holds a non-zero
    # plastic-strain increment; compat-2d.cfg's frames hold averaged rates.
    sed -e 's/^\[sim\]$/[sim]\nis_outputting_averaged_fields = no/' \
        -e 's/^max_steps = 200$/max_steps = 15/' \
        -e 's/^output_step_interval = 100$/output_step_interval = 15/' \
        "$old/compat-old.cfg" > "$old/compat-instant.cfg"
    [ "$(grep -cxE 'is_outputting_averaged_fields = no|max_steps = 15|output_step_interval = 15' \
        "$old/compat-instant.cfg")" = 3 ]
    # A frame with its marker file, from a build that can write one.
    if grep -q '"sim.has_separate_marker_file"' "$old/input.cxx"; then
        sed 's/^\[sim\]$/[sim]\nhas_separate_marker_file = yes/' \
            "$old/compat-old.cfg" > "$old/compat-markerfile.cfg"
        grep -q '^has_separate_marker_file = yes$' "$old/compat-markerfile.cfg"
    fi

    for b in "$@"; do
        case $b in
            default) flags= ;;
            *) flags="hdf5=${b:1:1} usemmg=${b:3:1}" ;;
        esac
        echo "== $name: build $b ${flags:+($flags)}"
        # No make clean between the builds: the Makefile's flag stamps recompile only what a
        # changed hdf5 or usemmg reaches.
        make -C "$old" -j"$(getconf _NPROCESSORS_ONLN)" ndims=2 opt=2 openmp=1 $flags > "$old/build.log" 2>&1 \
            || { tail -40 "$old/build.log"; exit 1; }
        run "$old/dynearthsol2d" "$old/compat-old.cfg" "$dir/$name-$b"
        run "$old/dynearthsol2d" "$old/compat-instant.cfg" "$dir/$name-$b-instant"
        if [ -f "$old/compat-markerfile.cfg" ]; then
            run "$old/dynearthsol2d" "$old/compat-markerfile.cfg" "$dir/$name-$b-markerfile"
            ls "$dir/$name-$b-markerfile"/compat.marker.*.vtkhdf > /dev/null
        fi
    done
    git worktree remove --force "$old"
}

make_all() {
    local out list commit name builds d
    mkdir -p "$1"
    out=$(cd "$1" && pwd)
    list=$(cat)
    for d in "$out"/*/; do
        [ -d "$d" ] || continue
        name=$(basename "$d")
        # only what this script made: a commit's folder, or one left incomplete
        [[ "$name" =~ ^([0-9a-f]{40}|tmp\.[A-Za-z0-9]{6})$ ]] || continue
        grep -q "^$name " <<< "$list" || rm -r "$d"
    done
    while read -r commit name builds; do
        if [ -d "$out/$commit" ]; then
            echo "== $name: in $1 already"
            continue
        fi
        # The commit's folder appears only when it is complete.
        d=$(mktemp -d "$out/tmp.XXXXXX")
        make_one "$commit" "$name" "$d" $builds < /dev/null
        mv "$d" "$out/$commit"
    done <<< "$list"
}

case ${1:-} in
    list) list "$2" ;;
    make) make_all "$2" ;;
    *) sed -n '2,/^set /p' "$0" | grep '^#'; exit 1 ;;
esac
