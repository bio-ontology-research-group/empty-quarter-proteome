#!/bin/bash
set -eo pipefail
export LC_ALL=C
awk 'NR==FNR{a[$1]=1;b[$2]=1;next} /^>/{h=$0;id=substr($1,2);split(id,g,"::");keep=NF>1 && (g[1] in a);next} keep && (id in b || (length>=110 && length<=190)){print h;print}' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz
