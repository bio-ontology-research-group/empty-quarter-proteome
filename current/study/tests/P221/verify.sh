set -eo pipefail
zcat bins.gz | awk -F'\t' 'NR==FNR{for(i=3;i<=4;i++)a[$i]=i;next}
$7 in a {s=$3+($6=="+"?-1:1); k=$1"::"$2"_"s;up[$7]=k;st[$7]=$6}
$15!="-" {p[$7]=$15;v[$7]=$6}
END{for(i in a){k=up[i];if(!k)exit 1; n[a[i]]++;if(k in p)m[a[i]]++;if(p[k]=="TPP_enzyme_C,TPP_enzyme_M,TPP_enzyme_N" && v[k]==st[i])h[a[i]]++}
for(j=3;j<=4;j++)print j,n[j],m[j],h[j]+0}' pairs -
awk '{n[$2]++;s[$2]+=$3-$4}END{for(i in n)a+=s[i]/n[i];print length(n),a/length(n)}' calls
