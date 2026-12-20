#!/bin/bash
set -eo pipefail
export LC_ALL=C
awk 'NR==FNR{a[$1]=1;next} /^>/&& NF==1{keep=0;next} /^>/{keep=(substr($1,2) in a)} keep' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum ids members.gz extract.sh
