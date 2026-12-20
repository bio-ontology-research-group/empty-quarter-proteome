set -euo pipefail
p=../analysis
t=tests/P149
zcat "$p"/revision/biology/results/all_marker_calls.tsv.gz | awk -F'\t' '$16~/TonB_dep_Rec/ && $2~/^R[SD]$/{print $1,$2,$20,$16,$3,$11}' >$t/calls
cat "$t/calls"
zcat "$p"/revision/order/raw/cluster.gz | awk 'NR==FNR{if($3=="same_batch")a[$1]=1;next} $1 in a{split($2,g,"::");print $1,g[1]}' "$t/calls" - |sort -u >$t/raw
diff <(awk '{print $1,$2}' "$t/carriers.tsv"|sort) <(grep -v "^T5PRr3" "$t/raw")
awk 'NR==FNR{split($4,b,";");x[$1]=b[2]" "b[4];next}{print $1,x[$2]}' "$p/sorting_draft/inputs/taxonomy_r232.tsv" "$t/raw"|sort|uniq -c
