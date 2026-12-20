#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' 'NF==16 {n[$1]++; if($14~/K[0-9][0-9][0-9][0-9][0-9]/)k[$1]++; if($14~/K00405/)want[$1 FS $2]=1} END{for(g in n)print g FS n[g] FS k[g]+0 > "coverage";for(c in want)print c > "wanted"}'
gzip -dc $(cat sources) | awk -F'\t' 'NR==FNR{w[$0]=1;next} ($1 FS $2 in w){print $1 FS $2 FS $3 FS $7}' | gzip > flanks.gz
sha256sum sources extract.sh coverage flanks.gz
