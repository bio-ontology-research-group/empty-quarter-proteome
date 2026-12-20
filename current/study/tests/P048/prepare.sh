set -eo pipefail
d=../../../analysis/sorting_draft
zcat $d/results/shortlist/shortlist_loci_genes.tsv.gz | awk -F'\t' 'NR==1||$1=="F27Dr1__single_SemiBin_111::F27Dr1_263647_7"' > loci
