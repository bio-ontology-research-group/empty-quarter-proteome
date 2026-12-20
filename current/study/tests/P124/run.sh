set -eu
D=../../../analysis
f=$D/revision/order/raw/cluster.gz
sha256sum -c freeze
cut -f17 ../P123/local.tsv|tail -n+2|sort -u >ids
gzip -dc "$f"|LC_ALL=C awk 'NR==FNR{a[$1];next} $1 in a' ids - >members
python3 count.py >counts
sha256sum "$f" ../P123/local.tsv "$D/sorting_draft/inputs/taxonomy_r232.tsv" members >hash
