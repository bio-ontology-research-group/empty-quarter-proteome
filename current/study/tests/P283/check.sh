set -eo pipefail
gzip -dc ../../../analysis/sorting_draft/inputs/og_by_species.tsv.gz | awk -F'\t' '$1~/::(S39PRr1_519398_6|F38PRr1_827251_34|T5Sr2_657355_12)$/ {print $1; n=split($3,a,",");for(i=1;i<=n;i++)hits[a[i]]++}END{for(k in hits)if(hits[k]==3)c++;print c+0}'
