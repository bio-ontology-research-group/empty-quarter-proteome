#!/bin/bash
set -eo pipefail
export LC_ALL=C
dir=/project/empty-quarter/data/catalog/gene-crosswalk-20261123/crosswalk
cut -d_ -f1 ids|sort -u|while read name; do gzip -dc "$dir/$name.tsv.gz"; done |awk -F'\t' 'NR==FNR{g[$1]=1;next} $2 in g {print $1,$9,$15,$7}' ids -|gzip -1 >map.gz
sha256sum map.gz
