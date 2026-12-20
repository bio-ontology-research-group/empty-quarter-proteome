set -eu
d=../../../analysis/sorting_draft
zcat "$d/results/shortlist/shortlist_loci_genes.tsv.gz"|awk -F'\t' 'NR==1||$1~/V54PRr1_714673_2$/' >../P040/windows
(cd ../P040 && python3 check.py && python3 contacts.py)
cut -f2 ../P040/windows|tail -n+2|sort -u |cmp - ids
sha256sum -c hash
python3 run.py
