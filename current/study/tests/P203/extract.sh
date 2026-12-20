#!/bin/bash
set -eo pipefail
export LC_ALL=C
awk 'NR==FNR{a[$1]=1;next} /^>/{keep=0;if(NF==1){og=substr($1,2);next}split(substr($1,2),v,"::");keep=(v[1] in a);if(keep)print $0,og;next} keep' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz ids
