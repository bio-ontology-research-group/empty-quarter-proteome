set -eo pipefail
zcat ../P108/bins.gz | awk -F'\t' 'NR==FNR{split($0,s," ");a[s[1]]=s[2];next}
$1 in a{
 k=$1 FS $2 FS $6 FS
 if($14~/(^|,)ko:K06718(,|$)/)A[k $3]=1
 if($8=="F38Dr3__single_SemiBin_96::F38Dr3_87927_42" && $14~/(^|,)ko:K00836(,|$)/)B[k $3]=1
 if($8=="48Sr2__self_SemiBin_567::48Sr2_1756395_2" && $14~/(^|,)ko:K06720(,|$)/)C[k $3]=1
}
END{for(i in C){split(i,x,FS);d=x[3]=="+"?1:-1;k=x[1] FS x[2] FS x[3] FS;if(A[k (x[4]-2*d)]&&B[k (x[4]-d)])print x[1]}}' ../P110/species - |sort -u >confirmed
diff confirmed <(awk '$7==1{print $1}' ../P110/diag.tsv |sort)
awk 'NR>1{m=$4+$5+$6>3?1:0; n[$2,m]++;h[$2,m]+=$7}END{for(i=0;i<2;i++)for(j=0;j<2;j++)print i,j,n[i,j],h[i,j]}' ../P110/diag.tsv
