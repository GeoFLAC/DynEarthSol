#!/bin/sh
# Bring one submodule to the commit that DES pins, for `make prepare`, from the root of DES.
#
# usage: get_submodule.sh <path> <a file the build needs in it> <who needs it>
#
# The commit comes from the main clone of a worktree, or from `origin` if that is a local DES,
# else from the submodule's URL. A nested submodule is <parent>/<name>, after its parent.
path=$1
file=$2
user=$3
parent=$(dirname "$path")
name=$(basename "$path")

parent_git() { git -C "$parent" "$@"; }
has_commit() { git -C "$1" cat-file -e "$want^{commit}" 2>/dev/null; }

# Stop if a URL does not answer in 30 s. git alone waits 300 s for each of its tries, and has no
# setting for that. The timer and git's helper processes can outlive this script, so they hold
# neither its output (`ssh <host> make` would wait for them) nor the pipe of `make -j`, on which
# make 3.81 waits: descriptors 3 to 9 are closed.
require_answer() {
    log=$(mktemp)
    git ls-remote "$1" HEAD >"$log" 2>&1 </dev/null 3>&- 4>&- 5>&- 6>&- 7>&- 8>&- 9>&- &
    probe=$!
    (sleep 30; kill $probe) >/dev/null 2>&1 3>&- 4>&- 5>&- 6>&- 7>&- 8>&- 9>&- &
    timer=$!
    if ! wait $probe; then
        cat "$log"
        rm -f "$log"
        echo "Error: cannot reach $1, which has $path $want."
        echo "       Without a network, use a git worktree, or clone a local DES that has its submodules."
        exit 1
    fi
    kill $timer 2>/dev/null
    rm -f "$log"
}

# Run a git command that needs a lock which a parallel build may hold: try again.
with_retry() {
    n=0
    until "$@"; do
        n=$((n + 1))
        [ $n -lt 10 ] || exit 1
        echo "   '$*' failed. Trying again..."
        sleep 1
    done
}

# Print the first local repository that has the commit: a checkout of the submodule, or git's
# own copy of it. In an empty submodule directory git would answer for DES, which does not have it.
local_source() {
    origin=$(git config remote.origin.url)
    for des in . "${origin#file://}"; do
        common=$(cd "$des" 2>/dev/null && cd "$(git rev-parse --git-common-dir)" 2>/dev/null && pwd) || continue
        for s in "$des/$path" "$common/modules/$(echo "$path" | sed 's|/|/modules/|g')"; do
            if has_commit "$s"; then
                (cd "$s" && pwd)
                return
            fi
        done
    done
}

update() {
    # The worktrees of a clone share its config, which `init` locks.
    with_retry parent_git submodule init "$name"

    src=$(local_source)
    if [ -z "$src" ]; then
        echo "   Submodule $path: $want is in no local source. Fetching it..."
        if [ -e "$path/.git" ]; then
            url=$(git -C "$path" config remote.origin.url)
        else
            url=$(parent_git config "submodule.$name.url")
        fi
        require_answer "$url"
        parent_git submodule update --progress --depth 1 "$name"
        return
    fi
    echo "   Updating submodule $path to $want from $src..."
    if [ -e "$path/.git" ]; then
        # An existing checkout ignores the URL, and asks its origin for a commit that no branch
        # holds: hence the direct fetch and --no-fetch.
        git -C "$path" fetch -q --update-shallow "$src" "$want" &&
            parent_git submodule update --no-fetch "$name"
        return
    fi
    # file://, as a plain path would copy files that another build is still writing. git refuses
    # it for a submodule unless protocol.file.allow is set.
    parent_git -c protocol.file.allow=always -c "submodule.$name.url=file://$src" \
        submodule update --depth 1 "$name" || return
    if [ "$(git -C "$path" config remote.origin.url)" = "file://$src" ]; then
        git -C "$path" remote set-url origin "$(parent_git config "submodule.$name.url")"
    fi
}

want=$(parent_git ls-files -s "$name" 2>/dev/null | cut -d' ' -f2)

if parent_git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    if parent_git submodule status "$name" | grep -q '^[-+]'; then
        update
    elif [ ! -f "$path/$file" ]; then
        # git reports the checkout, so only files are gone: edited files stay as they are.
        echo "   $path/$file is missing. Restoring the deleted files of submodule $path..."
        git -C "$path" ls-files -z --deleted | xargs -0 git -C "$path" checkout --
    fi
elif [ ! -f "$path/$file" ]; then
    echo "Error: $user requires the $path submodule, but git is unavailable or this source tree is not a git checkout."
    echo "       Please provide $path, e.g. with 'git submodule update --init --recursive $path'."
    exit 1
fi
