set -eu
export LC_ALL=C
raw=../../../../analysis/revision/order/raw
paste <(gzip -dc "$raw/cluster.gz") <(gzip -dc "$raw/strand.gz" | fold -w1) | awk 'NR==FNR{if($8=="test"&&$9=="1"){split($1,v,"::");ids[v[1]]=1}next}{split($2,v,"::");if(v[1] in ids) print}' ../../P254/rows.tsv - > genes
