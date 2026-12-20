set -eo pipefail
zcat tests/P088/bins.gz | awk '$6=="ko:K05343"{n[$1]++} END{for(g in n)if(n[g]==1)print g}' > tests/P102/single
awk -F'\t' 'FILENAME==ARGV[1]{split($4,a,";");f[$1]=a[5];o[$1]=a[4];next}
FILENAME==ARGV[2]{if($4=="missing")b[f[$1]]++;next}
{n[f[$1]]++;ord[f[$1]]=o[$1]}END{for(k in n)if(b[k]){print k,n[k],b[k];s+=(n[k]<b[k]?n[k]:b[k]);u[ord[k]]=1}print s,length(u)}' ../analysis/sorting_draft/inputs/taxonomy_r232.tsv tests/P087/results.tsv tests/P102/single
