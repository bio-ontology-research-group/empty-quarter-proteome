#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' 'NR==FNR{w[$0]=1;next} ($1 FS $2 in w){print $1 FS $2 FS $3 FS $7}' wanted - | gzip > flanks.gz
sha256sum sources extract.sh coverage flanks.gz
