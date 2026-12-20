set -euo pipefail
p=tests/P156
zcat ../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz | awk -F'\t' '$1~/V57PRr2_115942_2$/{
 k=$2 FS $3 FS $4 FS; i=k $6; pf[i]=$17;strand[i]=$9;gene[i]=$10;len[i]=int(($8-$7+1)/3);center[k]=$4
} END{for(k in center){
 j=center[k]; s=strand[k j];d=s=="+"?1:-1;u=k (j-d);a=k (j+d);v=k (j+2*d)
 if(strand[u]==s && strand[a]==s && pf[u]~/CstA/ && pf[a]~/ArsA_ATPase/){
 t=!(v in gene)?"missing":strand[v]!=s?"opposite":pf[v]=="-"?"unknown":pf[v]~/ArsA_ATPase/?"pair":"other"
 print gene[a],len[a]-1,t
 }}}' |sort >$p/index.txt
awk -F'\t' 'NR>1{print $2,$4,$9}' $p/calls.tsv |sort|diff - $p/index.txt
awk '{n[$3]++} END{for(k in n)print k,n[k]}' $p/index.txt
