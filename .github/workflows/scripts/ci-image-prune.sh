#!/bin/bash
# Deletes the versions of the CI images (ci-image-resolve.yml) that no live ref
# uses, tagged or not. The live refs are master and the merge commit of each
# open pull request, the commit its runs check out. Per live ref, the script
# reads from git which images its workflows use: the tag of each call of the
# builder, as resolve computes it, and each image a workflow names in full in a
# YAML value, not in a comment (before the builder, nvc-build.yml pulled
# nvhpc-build-env:latest); a name with no tag is :latest, as for docker pull.
# The builder is ci-image-resolve.yml, or ci-image.yml in a commit from before
# the rename; drop that name when no live ref has it.
# Per package it keeps the versions that carry one of these tags or
# buildcache, the versions a workflow pins by digest (@sha256:...), and the
# versions pushed in the last 14 days: builds in progress, and the tags of
# branches that run on push without a pull request. A package that a live ref
# names with a tag the script cannot read, an expression (pr-${{ matrix.tag }})
# or a shell variable, is not pruned; nor is any package if a live ref names a
# ghcr.io image whose owner or package the script cannot read.
#
# Not kept: the tag of an older commit of a live ref. A "re-run failed jobs"
# of a run on that commit fails to pull it; a new run builds it again, with the
# same packages (the Dockerfiles pin them).
#
#   ci-image-prune.sh plan <dir>    writes the plan to <dir>; deletes nothing
#   ci-image-prune.sh delete <dir>  deletes the versions of <dir>'s plan
#
# plan and delete stop if origin lists no master. plan stops if a tag master
# uses is missing, or if a kept version is an index
# (its children could be older and untagged, and would go). Before each DELETE,
# delete reads the live refs and the package's versions and tags again. It
# stops if a live ref moved, a pull request opened, or the package changed
# since the plan, other than by its own deletions: a push (a new index too), a
# tag that moved, or a deletion. A change between that check and the DELETE,
# about a second, is not seen; a run that needs the deleted tag builds it again.
#
# Runs in a clone of the repository, with python3 and PyYAML (both on GitHub's
# Ubuntu runners). Needs GH_TOKEN (pull-requests: read;
# packages: read for plan, write for delete), for plan docker logged in to
# ghcr.io, and for delete the repository's Admin role on each package, else 403.
set -eo pipefail
# A failed command inside $(...) stops the run too: a file that git cannot
# show must not hash as empty.
shopt -s inherit_errexit

ORG=GeoFLAC
REPO=$ORG/DynEarthSol
PACKAGES=(ci-env nvhpc-build-env nvhpc26-build-env)
KEEP_DAYS=14

mode=$1 dir=$2
[[ ($mode == plan || $mode == delete) && -n $dir ]] || {
    echo "usage: $0 plan|delete <dir>" >&2; exit 2; }

# "<sha> <ref>" of master and of each open pull request's merge commit. A pull
# request with a conflict has no merge commit and no runs. Stops if origin
# lists no master: ls-remote exits 0 on a ref it does not find.
live_refs() {
    local open refs
    open=$(gh api --paginate "repos/$REPO/pulls?state=open&per_page=100" \
             --jq '.[] | "refs/pull/\(.number)/merge"')
    refs=$(git ls-remote origin refs/heads/master 'refs/pull/*/merge' |
        awk -v open="$open" 'BEGIN { n = split(open, o, "\n"); for (i = 1; i <= n; i++) want[o[i]] }
             $2 == "refs/heads/master" || $2 in want { print $1, $2 }' | sort -k2)
    if ! grep -q ' refs/heads/master$' <<< "$refs"; then
        echo "::error::git ls-remote origin lists no refs/heads/master; stopping" >&2
        exit 1
    fi
    echo "$refs"
}

# <commit> <files...>: the tag resolve computes, from git objects.
tag_of() {
    local c=$1 f s; shift
    for f; do
        s=$(git cat-file blob "$c:$f" | sha256sum)
        echo "${s%% *}  $f"
    done | sha256sum | cut -c1-12
}

# <commit>: from the commit's workflows, parsed with PyYAML, per ghcr.io
# reference in a value (comments do not count), read up to a space, a quote,
# ; ) | & , ] or }, with each expression or variable in it (${{ }}, ${ },
# $NAME) as a part the script cannot read:
#   "image <package> <tag or sha256:...>" where the package and its tag or
#       digest are literal, latest where it has neither. An owner from an
#       expression counts as ours (ghcr.io/${{ env.REPO_LC }}/<package>,
#       which nvc-build.yml pushed before the builder);
#   "unresolved <package>" where its tag or digest is not;
#   "unresolved *" where its package is not; the builder's own reference
#       does not count, its tag is read from the calls;
#   nothing where a literal owner or namespace is not ours;
#   "builder <path>" where the commit has one; both names stop the run;
#   "call <name>|<files>" per job that calls the builder, each empty where the
#       call does not set it, spaces and newlines as one space. A call by
#       another path, or by the other name, stops the run;
#   "table <name>|<files>" per row of the builder's env IMAGES, where it has
#       one.
scan() {
    python3 - "$1" "$ORG" <<'EOF'
import re, subprocess, sys, yaml
c, org = sys.argv[1:]
OURS = [org.lower(), "dynearthsol"]
END = " \t\r\n'\"`;)|&,]}"
VAR = re.compile(r"\$\{\{.*?\}\}|\$\{[^}]*\}|\$[A-Za-z_][A-Za-z0-9_]*|\$", re.S)
NAME = re.compile(r"[a-z0-9-]+", re.I)
TAG = re.compile(r"[A-Za-z0-9._-]+")
DIGEST = re.compile(r"sha256:[0-9a-f]{64}")
def git(*a):
    return subprocess.run(["git", *a], check=True, capture_output=True, text=True).stdout
def strings(x):
    if isinstance(x, str):
        yield x
    elif isinstance(x, (dict, list)):
        for v in x.values() if isinstance(x, dict) else x:
            yield from strings(v)
def words(v):
    return " ".join(str(v or "").split())
# The reference that starts at s[i], with \0 for each part it cannot read.
def reference(s, i):
    out = []
    while i < len(s) and s[i] not in END:
        v = VAR.match(s, i) if s[i] == "$" else None
        out.append("\0" if v else s[i])
        i = v.end() if v else i + 1
    return "".join(out)
# A literal owner or namespace that is not ours; one it cannot read may be.
def theirs(path):
    if "\0" not in "".join(path):
        return [p.lower() for p in path] != OURS
    return any("\0" not in p and p.lower() != OURS[i] for i, p in enumerate(path[:2]))
BUILDERS = [".github/workflows/ci-image-resolve.yml", ".github/workflows/ci-image.yml"]
wfs = git("ls-tree", "--name-only", c, ".github/workflows/").split()
builders = [wf for wf in wfs if wf in BUILDERS]
if len(builders) > 1:
    sys.exit(f"::error::{c}: both {' and '.join(builders)}; nothing deleted")
builder = builders[0] if builders else None
if builder:
    print("builder", builder)
for wf in wfs:
    if not wf.endswith((".yml", ".yaml")):
        continue
    doc = yaml.safe_load(git("show", f"{c}:{wf}")) or {}
    for s in strings(doc):
        for r in re.finditer(r"ghcr\.io/", s, re.I):
            *path, last = reference(s, r.end()).split("/")
            name, tag, digest = re.fullmatch(r"([^:@]*)(?::([^@]*))?(?:@(.*))?", last, re.S).groups()
            if theirs(path):
                continue
            if not NAME.fullmatch(name):
                if wf != builder:
                    print("unresolved *")
            elif (tag is not None and not TAG.fullmatch(tag)
                    or digest is not None and not DIGEST.fullmatch(digest)):
                print("unresolved", name.lower())
            else:
                for ref in (tag, digest) if tag or digest else ("latest",):
                    if ref:
                        print("image", name.lower(), ref)
    jobs = doc.get("jobs") or {}
    for job_id, job in jobs.items():
        uses = str(job.get("uses", ""))
        if not any(b.rsplit("/", 1)[1] in uses for b in BUILDERS):
            continue
        if uses != f"./{builder}":
            sys.exit(f"::error::{c}: {wf}, job {job_id} calls {uses}; nothing deleted")
        w = job.get("with") or {}
        print(f'call {words(w.get("name"))}|{words(w.get("files"))}')
    if wf == builder:
        for row in str((doc.get("env") or {}).get("IMAGES") or "").splitlines():
            name, _, files = words(row).partition(" ")
            if name:
                print(f"table {name}|{files}")
EOF
}

# <commit>: "<package> <tag>" for each image the commit's workflows use,
# "<package> sha256:<hex>" for each one they pin by digest, and "<package> ?"
# for each one whose tag the script cannot read (? is never a tag; * as the
# package stands for every package).
uses() {
    local c=$1 out b src table lookup rows def_name def_files name files t
    out=$(scan "$c")
    sed -n -e 's/^image //p' -e 's/^unresolved \(.*\)/\1 ?/p' <<< "$out"
    b=$(sed -n 's/^builder //p' <<< "$out")
    [[ -n $b ]] || return 0

    src=$(git show "$c:$b")
    # resolve's lines, whole, and no other assignment of tag, image, FILES or
    # NAME, so that the tag computed here is the one resolve pushes. A failed
    # grep prints no count, which stops the run too. Since the IMAGES table,
    # resolve looks FILES up in it, and ci-image-build.yml builds every row;
    # before, each call named its files, with defaults in env.
    table=$(sed -n 's/^table //p' <<< "$out")
    if [[ -n $table ]]; then
        lookup=1 rows=$table
    else
        lookup=0
        def_name=$(sed -n "s/^ *NAME: \${{ inputs.name || '\(.*\)' }}$/\1/p" <<< "$src")
        def_files=$(sed -n "s/^ *FILES: \${{ inputs.files || '\(.*\)' }}$/\1/p" <<< "$src")
        if [[ -z $def_name || -z $def_files ]]; then
            echo "::error::$c: no NAME or FILES default in ${b##*/}; nothing deleted" >&2
            exit 1
        fi
        # The defaults (this workflow's own runs), then each call.
        rows=$({ echo "$def_name|$def_files"; sed -n 's/^call //p' <<< "$out"; } |
            while IFS='|' read -r name files; do echo "${name:-$def_name}|${files:-$def_files}"; done)
    fi
    # shellcheck disable=SC2016 # resolve's lines, verbatim
    if [[ $(grep -cxE ' *FILES=\$\(awk -v n="\$NAME" '"'"'\$1 == n \{ \$1 = ""; print substr\(\$0, 2\) \}'"'"' <<< "\$IMAGES"\)' <<< "$src") != "$lookup" ||
          $(grep -cxE ' *tag=\$\(sha256sum \$FILES \| sha256sum \| cut -c1-12\)' <<< "$src") != 1 ||
          $(grep -cxE ' *image="ghcr\.io/\$\{OWNER,,\}/dynearthsol/\$NAME:\$tag"' <<< "$src") != 1 ||
          $(grep -cE '(^|[^A-Za-z0-9_$"])(tag|image|FILES|NAME)\+?=' <<< "$src") != $((2 + lookup)) ]]; then
        echo "::error::$c: ${b##*/} computes its tag or image another way; nothing deleted" >&2
        exit 1
    fi

    sort -u <<< "$rows" | while IFS='|' read -r name files; do
        if [[ ! "$name $files" =~ ^[a-z0-9-]+\ [A-Za-z0-9._/\ -]+$ ]]; then
            echo "::error::$c: a ${b##*/} image with name or files '$name $files'; nothing deleted" >&2
            exit 1
        fi
        # shellcheck disable=SC2086 # files is a list of paths
        t=$(tag_of "$c" $files)
        echo "$name $t"
    done | sort -u
}

# <package>: "<id> <digest> <created_at> <tags...>" per version, tags sorted.
versions() {
    gh api --paginate "/orgs/$ORG/packages/container/dynearthsol%2F$1/versions?per_page=100" \
        --jq '.[] | [(.id | tostring), .name, .created_at] + (.metadata.container.tags | sort) | join(" ")'
}

# <package>: "<id> <tags...>" per version, sorted; delete compares it with plan's.
state() {
    versions "$1" | cut -d' ' -f1,4- | sort
}

if [[ $mode == plan ]]; then
    mkdir -p "$dir"
    live_refs > "$dir/refs"
    # By commit, not by ref name: a ref that moves after ls-remote is not read.
    # shellcheck disable=SC2046 # one commit per word
    git fetch -q --no-tags --depth=1 origin $(cut -d' ' -f1 "$dir/refs")
    : > "$dir/keep" ; : > "$dir/delete"
    while read -r sha ref; do
        uses "$sha" | sed "s|\$| $ref|"
    done < "$dir/refs" >> "$dir/keep"
    sed 's/^/live: /' "$dir/refs"
    sed 's/^/uses: /' "$dir/keep"

    since=$(date -u -d "-$KEEP_DAYS days" +%Y-%m-%dT%H:%M:%SZ)
    for p in "${PACKAGES[@]}"; do
        unread=$(awk -v p="$p" '($1 == p || $1 == "*") && $2 == "?" { print $3 }' "$dir/keep" | sort -u)
        if [[ -n $unread ]]; then
            echo "::notice::$p: not pruned; an image reference the script cannot read in ${unread//$'\n'/, }"
            continue
        fi
        v=$(versions "$p")
        cut -d' ' -f1,4- <<< "$v" | sort > "$dir/state.$p"
        keep=" buildcache $(awk -v p="$p" '$1 == p { printf "%s ", $2 }' "$dir/keep") "
        for t in $(tr ' ' '\n' <<< "$keep" | sort -u); do
            if ! awk -v t="$t" '{ for (i = 4; i <= NF; i++) if ($i == t) f = 1; if ($2 == t) f = 1 } END { exit !f }' <<< "$v"; then
                img=$p:$t; [[ $t == sha256:* ]] && img=$p@$t
                if [[ $t == buildcache ]] || grep -qxF "$p $t refs/heads/master" "$dir/keep"; then
                    echo "::error::$img is not in the package; nothing deleted"
                    exit 1
                fi
                echo "$img: not in the package; its ref's next run builds it"
            fi
        done

        n=0 kept=0
        while read -r id digest created tags; do
            n=$((n + 1))
            live=0
            for t in $digest $tags; do
                if [[ $keep == *" $t "* ]]; then live=1; fi
            done
            if [[ $live == 1 || $created > $since ]]; then
                kept=$((kept + 1))
                type=$(docker buildx imagetools inspect --raw \
                         "ghcr.io/${ORG,,}/dynearthsol/$p@$digest" | jq -r .mediaType)
                if [[ $type != application/vnd.oci.image.manifest.v1+json &&
                      $type != application/vnd.docker.distribution.manifest.v2+json ]]; then
                    echo "::error::$p@$digest (${tags:-untagged}) is a $type, not one image manifest; nothing deleted"
                    exit 1
                fi
            else
                echo "$p $id $tags" >> "$dir/delete"
                echo "$p: delete $id ($created) ${tags:-untagged}"
            fi
        done <<< "$v"
        echo "$p: $n versions, keep $kept (the tags above, buildcache, since $since)"
    done
    echo "$(($(wc -l < "$dir/delete"))) version(s) to delete"
    exit 0
fi

# delete; the plan is on fd 3, so no command in the loop reads it.
while read -r p id tags <&3; do
    # Plain assignments, not in a condition, so a failed query stops the run.
    now=$(live_refs)
    if [[ $now != "$(< "$dir/refs")" ]]; then
        diff "$dir/refs" - <<< "$now" || true
        echo "::error::The live refs changed since the plan (diff above); the rest is not deleted"
        exit 1
    fi
    now=$(state "$p")
    if [[ $now != "$(< "$dir/state.$p")" ]]; then
        diff "$dir/state.$p" - <<< "$now" || true
        echo "::error::$p changed since the plan (diff above); the rest is not deleted"
        exit 1
    fi
    out=$(gh api -X DELETE "/orgs/$ORG/packages/container/dynearthsol%2F$p/versions/$id" 2>&1) ||
        { echo "$out"; exit 1; }
    awk -v id="$id" '$1 != id' "$dir/state.$p" > "$dir/state.tmp"
    mv "$dir/state.tmp" "$dir/state.$p"
    echo "deleted $p $id ${tags:-untagged}"
done 3< "$dir/delete"
