#!/bin/bash
# Which build made each pin: reads the .manifest 'make store' moved into every orig-<case>.cfg/
# and prints one row per pin. Usage: ./pins.sh [case-substring]   (make pins [PIN=<case>])
#   vs-HEAD: head = the pin's commit is HEAD; ancestor = in HEAD's history; rewritten = the
#   commit object exists but is not in HEAD's history (a rebased branch); gone = no such
#   object; - = a pre-manifest pin. state_time/end_time are '-' on pins from builds that
#   predate those fields. Classify a drifted case here BEFORE 'make set' re-pins it.
cd "$(dirname "$0")" || exit 1
head=$(git rev-parse --short HEAD 2>/dev/null)
printf '%-44s %-22s %-9s %-26s %-3s %-26s %-6s %s\n' CASE REV vs-HEAD STATE_TIME OMP END_TIME KERNEL BRANCH
for d in orig-*.cfg/ orig-compaction-flow-tests/*.cfg/; do
    [ -d "$d" ] || continue
    case=${d#orig-}; case=${case%/}
    [ -n "$1" ] && [[ $case != *"$1"* ]] && continue
    m=$(ls "$d"*.manifest 2>/dev/null | grep -Ev '\.[0-9a-f]{7}\.' | head -1)
    if [ -z "$m" ]; then printf '%-44s %-22s %-9s %s\n' "$case" - - '(no manifest: pre-manifest pin)'; continue; fi
    val() { awk -v k="$1" '$1==k && $2=="=" {sub(/^[^=]*= */,""); print; exit}' "$m"; }
    rev=$(val rev); sha=${rev%-dirty}; sha=${sha##*-g}
    if [ -z "$sha" ]; then rel=-
    elif [[ $head == "$sha"* || $sha == "$head"* ]]; then rel=head
    elif git merge-base --is-ancestor "$sha" HEAD 2>/dev/null; then rel=ancestor
    elif git cat-file -e "$sha^{commit}" 2>/dev/null; then rel=rewritten
    else rel=gone; fi
    st=$(val state_time); et=$(val end_time)
    printf '%-44s %-22s %-9s %-26s %-3s %-26s %-6s %s\n' "$case" "${rev:--}" "$rel" \
        "${st:--}" "$(val omp_threads)" "${et:--}" "$(val kernel)" "$(val branch)"
done
