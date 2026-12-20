#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' 'NR==FNR{a[$1]=1;next} $8 in a' families - |gzip > calls.gz
sha256sum sources extract.sh families calls.gz
gzip -dc calls.gz|cut -f1,7 >ids
awk 'NR==FNR{a[$1]=1;b[$2]=1;next} /^>/{h=$0;id=substr($1,2);split(id,g,"::");keep=NF>1 && (g[1] in a);next} keep && (id in b){print h;print}' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz
