set -eo pipefail
export LC_ALL=C
d=../analysis
zcat "$d"/sorting_draft/inputs/og_annot.tsv.gz|awk -F'\t' '/K02392/{if($5!~/K02392/)exit 1;if($5=="ko:K02392")print $1}' > tests/P268/ids
zcat "$d"/revision/order/raw/cluster.gz |awk 'NR==FNR{a[$1];next} $1 in a' tests/P268/ids - > tests/P268/hits
python3 tests/P268/gate.py
