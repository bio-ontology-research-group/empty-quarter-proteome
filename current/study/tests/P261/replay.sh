set -eu
sha256sum -c tests/P261/freeze
python3 tests/P261/check.py
awk -F'\t' 'NR==FNR{split($1,a,"::");b[a[1]]++;next}$1=="M14"&&b[$2]{print $2,$4}' tests/P259/rows.tsv tests/P027/calls.tsv |sort -u
