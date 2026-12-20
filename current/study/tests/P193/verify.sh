set -eo pipefail
zcat members.gz |hmmsearch --cut_ga --cpu 2 --domtblout domains --noali pf.hmm - >verify.out
awk '!/^#/{print $1}' domains|sort -u|cmp - <(awk '!/^#/{print $1}' full.tbl|sort)
zcat ../P192/members.gz |awk '/^>/&&NF>1{print substr($1,2)}'|sort >orig
comm -23 orig <(awk '!/^#/{print $1}' domains|sort -u) |wc -l
awk 'FILENAME=="orig"{o[$1]=1;next} /^#/{next} FILENAME=="masked.tbl"{m[$1]=1;next} FILENAME=="domains"{if(!($1 in o)) a[$1]=$3;next} /^>/{i=substr($1,2); if(i in a) print i,a[i],(i in m),$9}' orig masked.tbl domains <(zcat members.gz)
zgrep -c '^>' members.gz
grep 'Target sequences' verify.out
