#!/bin/bash
# Deletes the versions of the CI images (ci-image.yml) that CI no longer needs,
# tagged or not. Keeps, per image:
#   - master's tag: a fork's pull request runs on it and cannot build it;
#   - buildcache, the layer cache;
#   - versions pushed in the last 14 days, a choice: an open branch's own tag
#     and the versions of a build in progress stay.
# A version is kept when any of its tags is kept. The next run that needs a
# deleted tag and can push builds it again, with the same packages (the
# Dockerfiles pin them). Accepted: a job that resolved an older branch tag just
# before the prune fails to pull it; its re-run builds it.
# Before it deletes anything, the script stops if master's tag or buildcache is
# missing, or is an index: the index's untagged children would go.
#
# Only lists unless DRY_RUN=0. Needs GH_TOKEN (packages: write), docker logged
# in to ghcr.io, master's docker/ in $MASTER, and the repository's Admin role on
# each package, else 403.
set -eo pipefail
: "${MASTER:?set MASTER to a checkout of master}"

ORG=GeoFLAC
KEEP_DAYS=14
since=$(date -u -d "-$KEEP_DAYS days" +%Y-%m-%dT%H:%M:%SZ)

delete=()

# <package name> <the files ci-image.yml hashes for it: its default for ci-env,
# nvc-build.yml's files: for nvhpc-build-env>
plan() {
    local name=$1; shift
    local api="/orgs/$ORG/packages/container/dynearthsol%2F$name/versions"
    local master_tag versions t type
    # The same tag as ci-image.yml's resolve.
    master_tag=$(cd "$MASTER" && sha256sum "$@" | sha256sum | cut -c1-12)

    # Per version: "<id> <created_at> <tags...>".
    versions=$(gh api --paginate "$api?per_page=100" --jq '.[] |
        [(.id | tostring), .created_at] + .metadata.container.tags | join(" ")')

    for t in "$master_tag" buildcache; do
        if ! grep -qE "^[0-9]+ [^ ]+ (.* )?$t( |$)" <<< "$versions"; then
            echo "::error::$name:$t is not in the package; nothing deleted"
            exit 1
        fi
        type=$(docker buildx imagetools inspect --raw \
                 "ghcr.io/${ORG,,}/dynearthsol/$name:$t" | jq -r .mediaType)
        if [[ $type != application/vnd.oci.image.manifest.v1+json &&
              $type != application/vnd.docker.distribution.manifest.v2+json ]]; then
            echo "::error::$name:$t is a $type, not one image manifest; nothing deleted"
            exit 1
        fi
    done

    local id created tags n=0 kept=0
    while read -r id created tags; do
        n=$((n + 1))
        if [[ $created > $since || " $tags " == *" $master_tag "* ||
              " $tags " == *" buildcache "* ]]; then
            kept=$((kept + 1))
        else
            delete+=("$api/$id")
            echo "$name: delete $id ($created) ${tags:-untagged}"
        fi
    done <<< "$versions"
    echo "$name: $n versions, keep $kept (master's tag $master_tag, buildcache, since $since)"
}

plan ci-env docker/Dockerfile.ci
plan nvhpc-build-env docker/Dockerfile.cuda docker/acc_check.cxx docker/nvcc_check.cu

echo "${#delete[@]} version(s) to delete"
[ "${DRY_RUN:-1}" != 0 ] && exit 0
for v in "${delete[@]}"; do
    # 404 means already deleted; any other error stops.
    if out=$(gh api -X DELETE "$v" 2>&1); then
        echo "deleted ${v##*/}"
    elif [[ $out == *"HTTP 404"* ]]; then
        echo "already gone ${v##*/}"
    else
        echo "$out"; exit 1
    fi
done
