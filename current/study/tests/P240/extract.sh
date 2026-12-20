#!/bin/bash
set -eo pipefail
export LC_ALL=C
touch exclude
gzip -dc $(cat sources) | awk -F'\t' -f select.awk bins - |gzip -1 > candidates.gz
gzip -dc candidates.gz > ids
awk 'NR==FNR{a[$1]=a[$2]=1;next} /^>/{id=substr($1,2);keep=NF>1 && (id in a) && /partial=00/;next} keep && !/[^ACDEFGHIKLMNPQRSTVWY]/{print ">"id;print}' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz candidates.gz sources bins extract.sh select.awk exclude
