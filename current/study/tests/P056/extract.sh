set -eo pipefail
R=../analysis
zgrep -iw DUF421 $R/sorting_draft/inputs/og_annot.tsv.gz >tests/P056/groups
gzip -dc $R/revision/order/raw/cluster.gz | LC_ALL=C awk 'NR==FNR{g[$1]=1;next} $1 in g' tests/P056/groups - >tests/P056/members
