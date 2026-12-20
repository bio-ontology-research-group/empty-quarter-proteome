set -eu
d=../analysis/sorting_draft/inputs
zcat "$d/og_by_species.tsv.gz" | awk -F'\t' 'NR==FNR{a[$1]=1;next} $1 in a{n=split($3,x,",");for(i=1;i<=n;i++)if($1~/932570_8$/)f[x[i]]=1;else b[x[i]]=1}END{for(i in f)if(i in b)print i}' tests/P067/ids - |sort >tests/P067/loci/ids
