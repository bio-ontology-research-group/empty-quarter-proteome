set -eu
S=../analysis/sorting_draft/inputs
gzip -dc "$S/og_by_species.tsv.gz" | awk -F '\t' '
NR==FNR {split($4,t,";"); ord[$1]=t[4]; ok[$1]=($2>=90 && $3<=5);next}
$1=="V17PRr1__single_SemiBin_147::V17PRr1_1027049_7" {n=split($3,x,",")}
$1=="V14Sr1__single_SemiBin_14_sub::V14Sr1_736955_2" {m=split($3,y,",");for(i in y) flag[y[i]]=1}
END{for(i in x){j=x[i]; if(j=="V42PRr2__single_SemiBin_33") exit 1
q+=ok[j];b+=flag[j];c+=ok[j]*flag[j]
if(!flag[j] && length(ord[j])>3){a[ord[j]]=1;if(ok[j]) h[ord[j]]=1}}
print n,m,b,q,c,length(a),length(h)
if(n!=596 || m!=497 || b!=275 || q!=282 || c!=137 || length(a)!=56 || length(h)!=37) exit 1}' "$S/taxonomy_r232.tsv" -
