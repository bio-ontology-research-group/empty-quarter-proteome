#!/bin/bash
set -eo pipefail
export LC_ALL=C
awk 'NR==FNR{a[$1]=1;next} /^>/&& NF==1{keep=(substr($1,2) in a)} keep' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz
gzip -dc $(cat sources) | awk -F'\t' 'NR==FNR{a[$1];next} $8 in a {print $8,$7,$1,$2,$3}' ids - >master
sha256sum ids sources extract.sh master
