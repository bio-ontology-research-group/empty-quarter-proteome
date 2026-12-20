# Run from project root
set -eo pipefail
R=../analysis
D=tests/P056/review
zcat $R/revision/order/raw/cluster.gz|LC_ALL=C awk -F'\t' 'NR==FNR{m[$1]++;next} $1 in m' "$D"/groups.tsv - > "$D"/joined.tsv
python3 "$D"/audit.py > "$D"/audit.log
