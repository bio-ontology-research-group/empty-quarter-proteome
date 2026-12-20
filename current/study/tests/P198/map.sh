set -eo pipefail
export LC_ALL=C
gzip -dc ../../../analysis/revision/order/raw/cluster.gz | awk 'NR==FNR{a[$1]=1;next} {split($2,v,"::");if(v[1] in a) print $2,$1}' ids - |gzip -1 >map.gz
