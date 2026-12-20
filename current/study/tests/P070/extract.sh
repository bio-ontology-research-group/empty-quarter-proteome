#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' 'NR==FNR{a[$1];next} $8 in a {print $8,$7,$1,$2,$3}' ids - >master
sha256sum ids sources extract.sh master
