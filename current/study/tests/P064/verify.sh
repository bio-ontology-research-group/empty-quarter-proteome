set -eo pipefail
awk -F '\t' 'NR==FNR{if($4==1&&$5==1&&$7==0){u[$1]=($6>0);n++}next}
($2 in u){key=$2 FS $3 FS $4; pos=$5*($9=="+"?1:-1)
if($5==0&&$16~/ko:K06720/){id[key]=$2;dir[key]=$9}
if(pos==-2&&$16~/ko:K06718/)a[key,$9]=1
if(pos==-1&&$16~/ko:K00836/)b[key,$9]=1}
END{for(k in id){g=id[k];if(a[k,dir[k]]&&b[k,dir[k]]){print g;cnt[u[g]]++}}print n,cnt[0],cnt[1] > "/dev/stderr"}' ../P041/counts.tsv ../P040/windows | sort > check.ids
diff check.ids <(awk -F '\t' '$4=="True"&&$12==0{print $1}' results.tsv|sort)
