set -eo pipefail
export LC_ALL=C
r=../analysis
d=$r/sorting_draft/inputs
p=tests/P268/independent
gzip -dc "$d/og_annot.tsv.gz" |awk -F'\t' '$5~/^ko:K(02390|02410|01803|00873)$/{print $1,$5,$6}' > "$p/annot"
gzip -dc "$r/revision/order/raw/cluster.gz"|awk 'NR==FNR{a[$1]=1;next} $1 in a' "$p/annot" - > "$p/osgenes"
gzip -dc "$d/og_by_species.tsv.gz"|awk 'NR==FNR{a[$1]=1;next} $1 in a' "$p/annot" - > "$p/oslists"
python3 "$p/score.py"
