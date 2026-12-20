set -eu
src=../../../analysis/sorting_draft
python3 --version
sha256sum "$src"/{inputs/taxonomy_r232.tsv,results/shortlist/shortlist_loci_genes.tsv.gz}
gzip -cd "$src/results/shortlist/shortlist_loci_genes.tsv.gz" | awk -F '\t' '
$1 ~ /::F33PRr1_1456961_16$|::F27Dr1_263647_7$/ {
k=$2 SUBSEP $3 SUBSEP $6; gene[k]=$10
if ($5==0) {
g=$2; n[g]++
if ($1~/::F33/) {r[g]=$3;i[g]=$6;s[g]=$9}
else {o[g]=$3;j[g]=$6;t[g]=$9}
}}
END{for(g in r) if(g in o && n[g]==2){
if(r[g]!=o[g]) {apart++;continue}
d=(j[g]-i[g])*(s[g]=="+"?1:-1)
if(d*d>1) {gap++; if(gene[g,r[g],i[g]+(j[g]>i[g]?1:-1)]) resolved++}
else if(s[g]!=t[g]) opposed++
else if(d==1) ordered++
else rev++
}
print ordered,rev,opposed,gap,resolved,apart
if(ordered!=230||rev!=11||opposed!=2||gap!=42||resolved!=42||apart!=67)exit 1}'
