#!/bin/bash
set -eo pipefail
export LC_ALL=C
awk 'NR==FNR{a[$1]=1;next} /^>/{keep=(substr($1,2) in a)} keep' ids /project/empty-quarter/data/catalog/proteins/orthogroups/all_rep_proteins.faa |gzip -1 >panel.gz
sha256sum panel.gz
