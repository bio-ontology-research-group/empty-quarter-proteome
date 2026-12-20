set -eu
export LC_ALL=C
d=../../../analysis
paste <(gzip -dc "$d/revision/order/raw/cluster.gz") <(gzip -dc "$d/revision/order/raw/strand.gz"|fold -w1) | awk -F'\t' 'NR==FNR{if($10=="ok")keep[$7];next} $2 in keep {print $2,$1,$3}' flanks.tsv - >raw
gzip -dc "$d/sorting_draft/inputs/og_annot.tsv.gz" |awk -F'\t' 'NR==FNR{if($10=="ok")keep[$8];next} $1 in keep {print $1,$6}' flanks.tsv - >anno
python3 verify.py
