#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' 'NR==FNR{g[$1]=1;next} ($1 in g)&&$15=="Usp"' genomes - >usp.tsv
cut -f7 usp.tsv >ids
awk 'NR==FNR{a[$1]=1;next} /^>/&& NF==1{keep=0;next} /^>/{keep=(substr($1,2) in a)} keep' ids /project/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_all_seqs.fasta | gzip -1 >members.gz
sha256sum members.gz usp.tsv ids genomes sources extract.sh
