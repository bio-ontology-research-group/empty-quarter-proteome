#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' 'NR==FNR{a[$1]=1;next} $8 in a' families - |gzip > calls.gz
sha256sum sources extract.sh families calls.gz
