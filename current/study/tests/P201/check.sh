set -eu
awk '!/^#|^rev/ && $19-$18>=79 {print $1}' ../P198/confirm.dom |sort -u > ids
wc -l ids
zcat ../P198/map.gz |awk 'NR==FNR{h[$1];next} $1 in h {split($1,a,"::");print a[1],$2}' ids - |sort -u > clusters
awk 'NR==FNR{sub("\r$","");ord[$5]=$2;next} ord[$1]!="o__Cytophagales" && $2!~ /_(1138672_4|173792_4|173792_7)$/ && ++n[$1]==2 {print ord[$1]}' ../P196/matched.tsv clusters|sort|uniq -c
