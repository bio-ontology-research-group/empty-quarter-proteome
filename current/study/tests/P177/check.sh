set -eo pipefail
sha256sum -c freeze
gzip -dc ../P055/bins.gz | awk -F'\t' 'NR==FNR{if(FNR>1){split($0,r,",");a[r[6]]=r[4]; o[r[6]]=r[2];f[r[6]]=r[7];g[r[1]]=1}next}
$1 in g{
 if($14~/^ko:(K01738|K12339)$/){bg++;seen[$1]=1}
 if($7 in a){k=$1 FS $2 FS ($3+($6=="+"?1:-1));want[k]=$7}
 key=$1 FS $2 FS $3;id[key]=$7;ko[key]=$14
}
END{for(k in want){i=want[k];if(f[i]!=id[k])exit 1;x=a[i];n[x]++;orders[o[i]]=1
 if(ko[k]~/K01738|K12339/){print id[k],ko[k],o[i];h[x]++;ord=o[i]}
 if(ko[k]=="-")missing[x]++;else if(ko[k]~/,/)multi[x]++;else single[x]++
 count[o[i],x]++}
 print bg,length(seen),length(orders),count[ord,1]
 for(x=0;x<=1;x++)print x,n[x],h[x]+0,single[x],multi[x],missing[x]
 if(n[0]!=80||n[1]!=80||h[0]||h[1]!=1||single[0]!=32||single[1]!=23)exit 1}' ../P176/sites.csv -
