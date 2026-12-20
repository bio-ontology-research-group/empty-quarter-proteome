#!/bin/bash
set -eo pipefail
export LC_ALL=C
s=/scratch/project/work/proteome-domainless-refit-20261216/archive_subset/explore/master
ls "$s"/*.tsv.gz >sources
test $(wc -l <sources) = 473
gzip -dc "$s"/*.tsv.gz | awk -F'\t' '$12=="COG3795" || $8=="30PRr3__self_SemiBin_152_sub::30PRr3_1046076_3" {print > "calls"} {a[$1]++;b[$1]+=($12!="-" && $12!="")} END{for(g in a) print g,a[g],b[g]}' >coverage
sha256sum sources calls coverage
