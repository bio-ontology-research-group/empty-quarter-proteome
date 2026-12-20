set -eo pipefail
d=../../../analysis/sorting_draft
zcat $d/results/shortlist/shortlist_loci_genes.tsv.gz | awk -F'\t' 'NR==1||$1=="64PRr2__single_SemiBin_15::64PRr2_1897504_4"' > loci
(zcat $d/inputs/og_annot.tsv.gz|awk -F'\t' '$6~/Ald_Xan_dh_C/{print $1}'; awk -F'\t' 'NR>1 && ($5==0||$17~/Ald_Xan_dh_C/){print $11}' loci)|LC_ALL=C sort -u >ids
