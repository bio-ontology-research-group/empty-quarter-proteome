set -eu
hmmpress -f models
hmmscan --cut_ga --domtblout scan.tsv models all.fa >scan.log
awk '!/^#/{print $4,$2,$18,$19}' scan.tsv|sort >scanned
awk '!/^#/{print $1,$5,$18,$19}' hits.tsv|sort >searched
cmp scanned searched
cut -d' ' -f1 scanned |uniq -c|awk '$1!=2{exit 1}END{print NR,"double matches"}'
awk -F '\t' '/Peptidase/{n++;g[$2]++;o[$3]++;if($4!="True")exit 1}END{print n,length(g),length(o)}' calls.tsv
