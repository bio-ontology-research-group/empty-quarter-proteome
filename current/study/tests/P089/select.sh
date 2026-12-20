set -eo pipefail
zcat ../../../analysis/sorting_draft/inputs/og_by_species.tsv.gz |awk -F'\t' '$1=="F41Dr3__self_SemiBin_295::F41Dr3_145410_8"{print $3}'|tr , '\n'|sort -u >ids
test $(wc -l <ids) = 147
