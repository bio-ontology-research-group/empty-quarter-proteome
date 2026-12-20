set -eo pipefail
zcat ../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz | awk -F'\t' '
NR==FNR{target[$3]=1;next}
$1~/::F33PRr1_1456961_16$/{
 k=$2 FS $3 FS $4; j=$6-$4; l=k FS j;pf[l]=$17;strand[l]=$9;gene[l]=$10;family[l]=$11;ok[l]=(($8-$7+1)%3==0)
 if(!j) d[k]=$9=="+"?1:-1
}
END{for(k in d){
 t=d[k];z=k FS 0;a=k FS t;b=k FS (2*t)
 if(!((k FS (-t)) in gene && (k FS (-2*t)) in gene && ok[a] && ok[b] && ok[z]))continue
 if(target[gene[z]]) print gene[a],strand[a]==strand[z]&&pf[a]=="CCG,FAD-oxidase_C,FAD_binding_4,Fer4_8",strand[b]==strand[z]&&pf[b]=="CCG,FAD-oxidase_C,FAD_binding_4,Fer4_8",strand[a]==strand[z]&&pf[a]=="-"
 else if(strand[a]==strand[z]&&family[a]~/::F27Dr1_263647_7$/){n++;m+=pf[a]=="CCG,FAD-oxidase_C,FAD_binding_4,Fer4_8"}
}print n,m >"/dev/stderr"}' ../P220/calls.tsv - |sort >absolute
diff absolute <(awk '{print $9,$3,$4,$5}' calls.tsv|sort)
awk '$2{n++}$3{m++}$4{u++}END{print NR,n,m,u}' absolute
awk -F'\t' 'BEGIN{OFS="\t"}{print $1,$5,$6,$7,$8,$9,$10}' review/independent.tsv|sort |diff - <(cut -f2-8 calls.tsv|sort)
awk -F'\t' '{n[$1]++; a[$1]+=$3+$5} END{for(i in n){k++;z+=a[i]/n[i]} print k,z/k}' calls.tsv
awk -F'\t' 'NR==FNR{if($3==1)a[$9]=1;next} $10 in a{print $10,$11,$17}' calls.tsv ../P210/loci|sort -u|cut -d' ' -f2|sort|uniq -c
