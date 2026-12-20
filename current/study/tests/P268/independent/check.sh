set -eo pipefail
export LC_ALL=C
r=../analysis
d=$r/sorting_draft/inputs
p=tests/P268/independent
gzip -dc "$d/og_annot.tsv.gz" |awk -F'\t' '$5=="ko:K02392"{print $1}' > "$p/rod"
awk -F'\t' '$20=="original"&&$21=="root-adjacent"&&$13=="N"{print $1,$14}' "$r/revision/biology/results/figure3d_source_rows.tsv" |sort -u > "$p/markers"
cat "$p/markers" "$p/rod" > "$p/filter"
gzip -dc "$r/revision/order/raw/cluster.gz"|awk 'NR==FNR{a[$1]=1;next} $1 in a' "$p/filter" - > "$p/genes"
gzip -dc "$d/og_by_species.tsv.gz"|awk 'NR==FNR{a[$1]=1;next} $1 in a' "$p/filter" - > "$p/lists"
python3 "$p/compare.py"
