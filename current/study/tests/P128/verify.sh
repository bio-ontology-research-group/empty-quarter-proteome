awk 'FNR==NR{if($1!="#")b[$1]=$20-1-($16>2?$16-2:0);next}
$4==0 && $13==1{for(i=0;i<=$3;i++){n[i]++;x=b[$1]-($9>$10?$9:$10);a[i]+=x>=20;c[i]+=x>=24}}END{for(i in n)print i,n[i],a[i],c[i]}' ../P043/allga.dom ../P116/results.tsv
