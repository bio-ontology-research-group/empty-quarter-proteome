set -eu
hmmpress -f models
hmmscan --max --cut_ga --domtblout independent.dom models all.fa >independent.log
awk '!/^#/{print $4,$6,$1,$14,$18,$19}' independent.dom|sort >reverse
sort all.hits |diff - reverse
zcat bins.gz|tr ' ' '\t'|awk -F'\t' 'NR==FNR{if($5>=-2&&$5<=2&&$16=="ko:K05343")local[$10]=1;next} $6=="ko:K05343"{print $1,$4,local[$4]+0}' ../P086/windows.tsv - >raw
awk 'FILENAME=="reverse"{if($3=="Alpha-amylase"){end[$1]=$6;aa[$1]=1}else{hit[$1]=1;if(!start[$1]||start[$1]>$5)start[$1]=$5}len[$1]=$2;next}
{g=$1;k=$2;n[g]++;near[g]+=$3;print g,k,$3,len[k],aa[k]+0,hit[k]+0,aa[k]&&hit[k]&&end[k]<start[k]}' reverse raw >calls
awk 'NR==FNR{n[$1]++;next}n[$1]>1' calls calls >paired
awk '{print $3,$5,$6,$7}' paired|sort|uniq -c
for i in 0 1;do awk -v i=$i '$3==i{print $4}' paired|sort -n|xargs; done
awk '$6{print $1}' paired|sort -u|wc -l
