set -eu
d=../../../analysis
export LC_ALL=C
paste <(gzip -dc "$d/revision/order/raw/cluster.gz") <(gzip -dc "$d/revision/order/raw/strand.gz"|fold -w1) | awk -F'\t' 'NR==FNR{if($8=="test"){split($1,a,"::");keep[a[1]]}next}{split($2,a,"::");if(a[1] in keep)print}' rows.tsv - > subset
awk -F'\t' 'NR==FNR{f[$1];next} $1 in f{print $1,$6}' subset <(gzip -dc "$d/sorting_draft/inputs/og_annot.tsv.gz") > labels
python3 verify.py
rm subset
