set -eo pipefail
export LC_ALL=C
gzip -dc bins.gz|awk -F'\t' '$14~/K10674/{print $1}'|sort -u >allD
awk -F'\t' '$5==0&&$16~/K06720/{print $2}' ../P040/windows|sort -u >allC
awk -F'\t' '$5==0&&$16~/K06720/{c[$2,$3,$4]=1} $16~/K10674/{d[$2,$3,$4]=$2}END{for(k in c)if(k in d) print d[k]}' ../P040/windows|sort -u >nearD
comm -12 allC allD >joint
wc -l allC allD joint nearD
comm -23 joint nearD|wc -l
awk '$4>0&&$6>0&&!$7{print $1}' counts.tsv|sort|cmp - <(comm -23 joint nearD)
