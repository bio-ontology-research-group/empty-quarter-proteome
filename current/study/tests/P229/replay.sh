set -eo pipefail
export LC_ALL=C
awk '$4==1{sub(/\r$/,"",$5);print $5}' ../P196/matched.tsv|sort -u >carriers
test $(wc -l <carriers) = 53
gzip -dc ../P198/members.gz | awk 'NR==FNR{a[$1]=1;next} /^>/{split(substr($1,2),b,"::");ok=(b[1] in a && /;partial=00;/);id=$1;next} ok{sub(/\*$/,"");if(/^[ACDEFGHIKLMNPQRSTVWY]+$/)print id"\n"$0;ok=0}' carriers - | hmmsearch --cpu 3 -T 22 --domT 22 --domtblout independent.dom ../P043/fas.hmm - >/dev/null
awk '!/^#/&&$19>=$18+79{print $1}' independent.dom|sort -u >direct
awk 'NR==FNR{a[$1]=1;next} $2 in a{print $1}' carriers ../P198/results.tsv|sort -u |diff - direct
wc -l direct
