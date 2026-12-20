set -eu -o pipefail
export LC_ALL=C TMPDIR=$PWD
r=../../../analysis/revision
sha256sum members.gz "$r"/order/raw/cluster.gz "$r"/annotations/marker_annotation_evidence.tsv "$r"/discovery/results/matches.tsv
zcat "$r"/order/raw/cluster.gz | awk 'NR==FNR{a[$1]=1;next} $1 in a' ids - |sort >cluster.tsv
cut -f1,2 map.tsv|sort|cmp - cluster.tsv
echo 'cluster membership exact'
