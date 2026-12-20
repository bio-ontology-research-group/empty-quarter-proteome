set -eu
(cd ../.. && sha256sum -c tests/P056/freeze)
sha256sum -c diag.freeze
cmp members review/joined.tsv
awk '!/^#/&&($17-$16+1)*2>=$3 {if($2~/PF20730/)e[$4]=$19;else b[$4]=$18} END{for(i in e)if(e[i]<b[i])print i}' hmmscan.tbl|LC_ALL=C sort >ordered
zcat members.gz|awk '/^>/&&/partial=00;/{print substr($1,2)}'|LC_ALL=C sort >complete
LC_ALL=C comm -12 ordered complete|cmp - dual
awk 'NR==FNR{g[$1]=1;next} $2 in g{split($2,a,"::");print a[1],$1}' dual members |sort -u | awk '{n[$1]++;if($2~/::58Sr1_736255_2$/)a[$1]=1;if($2~/::59PRr1_90562_69$/)b[$1]=1}END{for(i in n)if(n[i]>1){x+=a[i];y+=b[i]}print x,y;if(x!=155||y!=27)exit 1}'
hmmsearch -h|head -2
