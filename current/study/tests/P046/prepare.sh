set -eo pipefail
zcat ../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz | awk -F'\t' '$1=="58Sr1__single_SemiBin_123::58Sr1_980504_63" && $5==0{print $2,$10}' >ids
