#!/bin/bash
set -eo pipefail
cd /scratch/USER/eq-novelty-20261218
awk 'NR==FNR{a[$1]=1;next} /^>/{keep=0;if(NF>6){id=substr($1,2);print id,$3,$5,$7;keep=(id in a);if(keep)print $1 >"local.faa"}next} keep{print >"local.faa"}' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >coords.gz
sha256sum coords.gz local.faa >coords.sha
