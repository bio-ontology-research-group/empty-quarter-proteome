set -eo pipefail
hmmpress -f models
cat discovery.fa rest.fa >all.fa
hmmscan --cpu 1 --max --cut_ga --domtblout scan.dom models all.fa >scan.log
awk '!/^#/{print $1,$5,$16,$17,$18,$19}' discovery.dom rest.dom|sort >expected
awk '!/^#/{print $4,$2,$16,$17,$18,$19}' scan.dom|sort >observed
diff expected observed
zcat members.gz|awk '/^>/ && NF>1 {print "F"substr($1,2),($0~/partial=00;/)}' >headers
awk 'NR==FNR{split($1,b,"::");g[$1]=b[1];total[b[1]]=1;if($2){complete[$1]=1;ok[b[1]]=1};next}
{if($2!="PF08309.18" || !($1 in g))exit 1; h[$1]=1;if($1 in complete){f[$1]=1;gen[g[$1]]=1;if($4-$3>=29){if(lastend[$1] && lastend[$1]<$5){print $1;pair[$1]=1;pg[g[$1]]=1};lastend[$1]=$6}}}
END{print length(total),length(g),length(ok),length(complete),length(h),length(f),length(gen),length(pair),length(pg)}' headers <(sort -k1,1 -k5,5n observed)
hmmsearch -h|head -2
python3 -c 'import sys,Bio,pandas;print(sys.version,Bio.__version__,pandas.__version__)'
