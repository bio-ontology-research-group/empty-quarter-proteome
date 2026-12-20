set -eu
f=../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz
zcat "$f"|awk -F'\t' '($1~/51PRr2_198026_10$|62PRr2_1463652_1$/ && ($5==1||$5==-1))||($1~/F6Dr2_414648_3$/ && $5==0)' >windows
cut -f10 windows|sort -u >ids_all
