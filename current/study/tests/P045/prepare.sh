set -eo pipefail
zcat ../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz | awk -F'\t' '$1=="59PRr1__self_SemiBin_426::59PRr1_573112_5" && $5==0{print $2,$10}' >ids
