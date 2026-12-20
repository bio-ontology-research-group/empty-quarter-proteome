#!/bin/bash
set -eo pipefail
export LC_ALL=C
awk 'NR==FNR{a[$1]=1;next} /^>/&& NF==1{family=substr($1,2);full=(family in a);next} /^>/{keep=full||(substr($1,2) in a);if(keep)print ">"family} keep' ids_all /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz
