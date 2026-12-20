#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' 'NR==FNR{g[$1]=1;next} $1 in g' genomes - |gzip >bins.gz
sha256sum genomes sources bins.gz
