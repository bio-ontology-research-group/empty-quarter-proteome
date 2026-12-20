#!/bin/bash
set -eo pipefail
export LC_ALL=C
s=/scratch/project/work/proteome-domainless-refit-20261216/archive_subset/explore/master
ls "$s"/*.tsv.gz >sources
test $(wc -l <sources) = 473
gzip -dc "$s"/*.tsv.gz | awk -F'\t' 'NR==FNR{a[$1];next} $1 in a {print $1,$2,$3,$7,$8,$14}' ids - |gzip -1 >bins.gz
sha256sum bins.gz sources
