#!/bin/bash
set -eo pipefail
export LC_ALL=C
awk 'NR==FNR{a[$1]=1;next} /^>/{split(substr($1,2),v,"::");keep=(NF>1 && v[1] in a)} keep' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz ids
