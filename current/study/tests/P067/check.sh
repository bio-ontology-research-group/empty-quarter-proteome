set -eu
d=../analysis/sorting_draft/inputs
zcat "$d/og_annot.tsv.gz" | awk -F'\t' '$4=="V"&&$5=="ko:K18138"&&$6=="ACR_tran"{print $1}' > tests/P067/ids
zcat "$d/og_by_species.tsv.gz" | awk -F'\t' 'NR==FNR{a[$1]=1;next} $1 in a{n=split($3,x,",");for(i=1;i<=n;i++)if($1~/932570_8$/)f[x[i]]=1;else b[x[i]]=1}END{for(i in f)if(i in b)print i}' tests/P067/ids - | awk -F'\t' 'NR==FNR{a[$1]=1;next}$1 in a{n++;split($4,x,";");o[x[4]]=1}END{print n,length(o)}' - "$d/taxonomy_r232.tsv"
