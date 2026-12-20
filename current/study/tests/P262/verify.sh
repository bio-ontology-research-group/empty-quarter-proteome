set -eu
awk -F'\t' '/^>/{k=substr($0,2);getline;c[k]=gsub(/C/,"");next} $1==258||$1==260{if(!($3 in c && $4 in c && c[$3]==$7 && c[$4]==$8))exit 1; z=(c[$3]+c[$4]<4);n[$1]++;f[$1]+=z;a[$2]+=z;b[$2]++;p[$2]=$1} END{for(i in b){t[p[i]]+=a[i]/b[i];m[p[i]]++}for(i in n)print i,n[i],f[i],m[i],t[i]/m[i]}' tests/P{258,260}/panel.fa tests/P262/pairs.tsv
