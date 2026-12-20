set -eu
zcat ../P088/bins.gz |cut -d' ' -f1-4 |awk 'NR==FNR{if($4<=616&&$5&&!$6) use[$2]=$3+1;next}
{key=$1 FS $2 FS;seen[key $3]=1;if($4 in use){c[$4]=key;i[$4]=$3;if(use[$4]==2)h[$1]=$4;else a[$4]=$1}}
END{for(k in a){g=a[k];l=h[g];if(l && (c[k]!=c[l] || (i[k]-i[l])^2>4) && (c[k] (i[k]+1) in seen)&&(c[k] (i[k]-1) in seen)&&(c[l] (i[l]+1) in seen)&&(c[l] (i[l]-1) in seen))print g}}' ../P088/paired - |sort -u >verified
awk 'NF==4&&$4!="-"{print $1}' log |sort|diff - verified
wc -l verified
