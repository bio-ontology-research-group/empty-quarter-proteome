set -eo pipefail
export LC_ALL=C
gzip -dc ../P041/bins.gz | awk -F'\t' 'NR==FNR{split($4,t,";");ord[$1]=t[4];next}
$14~/(^|,)ko:K06718(,|$)/{a[$1]=1}
$14~/(^|,)ko:K00836(,|$)/{b[$1]=1}
$8=="V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2" && $14~/(^|,)ko:K06720(,|$)/{c[$1]=1}
{d=$14~/(^|,)ko:K15783(,|$)/;e=$14~/(^|,)ko:K15784(,|$)/;if(d&&!e)D[$1]=1;if(e&&!d)E[$1]=1}
END{for(i in c)if(a[i]&&b[i]){n++;if(D[i]){x++;u[ord[i]]=1};if(E[i]){y++;v[ord[i]]=1}};for(i in u)k+=v[i]+0;print n,x,y,k}' ../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv -
