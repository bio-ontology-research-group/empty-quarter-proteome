#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' 'BEGIN{getline b <"ids"} $8==b || $15 ~ /(^|,)SBP_bac_11(,|$)/ {print $1,$7,$8,$15}' > roster
awk 'NR==FNR{a[$2]=1;next} /^>/{keep=(NF>1 && substr($1,2) in a)} keep' roster /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum roster members.gz sources ids
