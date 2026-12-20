set -eu
hmmpress -f models
awk -F'\t' 'FILENAME==ARGV[1]{if(FNR>1) a[$3]=1;next} FILENAME==ARGV[2]{if(FNR>1&&$11<300&&$22<300)a[$18]=1;next} /^>/{split($0,h," ");k=substr(h[1],2);ok=(k in a && /partial=00/);next}ok{sub(/\*$/,"");s[k]=s[k]$0}END{for(k in s)print ">" k "\n" s[k]}' ../P053/targets ../P081/pairs <(zcat ../P053/members.gz ../P081/members.gz) >check.fa
hmmscan --max --cut_ga --domtblout scan.tbl models check.fa >scan.log
awk '!/^#/&&2*($17-$16+1)>=$3{print $4,$1,$18,$19}' scan.tbl |sort > observed
awk '!/^#/&&$1!~/^rev|\|/&&2*($17-$16+1)>=$6{print $1,$4,$18,$19}' all.tbl|sort >expected
diff observed expected
test "$(grep -c '^>' check.fa)" = 220
awk '$2=="Sigma70_r2"{e[$1]=$4} $2=="Sigma70_r4_2"&&e[$1]&&e[$1]<$3{print $1}' observed >dual
wc -l dual
awk 'NR==FNR{a[$1]=1;next} FNR>1{n[$4]++;s[$4]+=($3 in a);if(!($3 in a))b[$1]=1;g[$1]=1}END{for(i in n)print i,s[i],n[i];print length(g)-length(b)}' dual ../P053/targets
