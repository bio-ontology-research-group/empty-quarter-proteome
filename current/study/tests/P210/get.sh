set -eu
d=../../../analysis
zcat "$d"/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz | awk -F'\t' 'NR==1||$1~/::(F33PRr1_1456961_16|F27Dr1_263647_7|V30PRr1_1521815_49)$/' > loci
cut -f1 loci|sort|uniq -c
