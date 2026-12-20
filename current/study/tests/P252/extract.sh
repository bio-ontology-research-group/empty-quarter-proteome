set -eo pipefail
export LC_ALL=C
raw=../../../analysis/revision/order/raw
(cd "$raw" && sha256sum -c cluster.sha)
head -12 ../P251/verified > bins
zcat "$raw/cluster.gz" | grep -Ff <(awk '{print $1"::"}' bins) | awk -F'\t|::' 'NR==FNR{split($1,a," ");b[a[1]]=1;next} $3 in b' bins - > local.tsv
