#!/bin/bash
set -eo pipefail
export LC_ALL=C
awk 'NR==FNR{a[$1];next} /^>/{split(substr($1,2),b,"::");if(NF==1) f=substr($1,2); keep=NF>1 && (b[1] in a); if(keep) print $0" family="f;next}keep' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz
