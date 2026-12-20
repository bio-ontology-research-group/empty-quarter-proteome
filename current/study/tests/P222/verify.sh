set -eu
sha256sum -c freeze
awk '{print $1,$2,$5,$6,$7,$8,$9,$10,$11,$12}' matched |sort >comparison
tr '\t' ' ' <review/pairs.tsv|sort |cmp - comparison
echo 'All coordinates, gaps, lengths and order assignments agree.'
