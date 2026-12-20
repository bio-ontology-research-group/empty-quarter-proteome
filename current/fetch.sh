#!/usr/bin/env bash
# Run in a fresh checkout. The optional argument is an existing local archive directory.
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# == 1 ]]; then
    cache=$(realpath "$1")
elif [[ $# == 0 ]]; then
    cache="$PWD/.archives"
    mkdir -p "$cache"
    source_path=/ibex/project/c2014/EmptyQuarter_Data/processed/proteome-20261220
    remote=${IBEX_HOST:-ilogin.ibex.kaust.edu.sa}
    if [[ -n ${IBEX_USER:-} ]]; then remote="${IBEX_USER}@${remote}"; fi
    while read -r hash file; do
        rsync -rt --partial --progress "$remote:$source_path/$file" "$cache/"
    done < bulk.sha256
else
    echo "Usage: bash fetch.sh [local-archive-directory]" >&2
    exit 2
fi
manifest="$PWD/bulk.sha256"
(cd "$cache" && sha256sum --check "$manifest")
while read -r hash file; do
    tar --zstd --no-same-owner --skip-old-files -xf "$cache/$file"
done < bulk.sha256
sha256sum --quiet --check inputs.sha256
echo 'Extended inputs verified.'
