#!/bin/bash
set -eo pipefail
export LC_ALL=C
gzip -dc $(cat sources) | awk -F'\t' '$15~/Sulfate_transp/ || $8=="V45PRr1__self_SemiBin_488::V45PRr1_161295_16"{print $1,$2,$3}' > anchors
gzip -dc $(cat sources) | awk 'NR==FNR{for(i=-2;i<=2;i++)a[$1,$2,$3+i]=1;next} ($1,$2,$3) in a' anchors - |gzip >window.gz
sha256sum sources extract.sh anchors window.gz
