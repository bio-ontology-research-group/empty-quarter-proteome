set -eo pipefail
awk -F'\t' 'NR>1 && $7==0 && $10==1{print $1}' sample.tsv >retained
zcat ../P108/bins.gz|awk -F'\t' 'NR==FNR{a[$1];next} $1 in a && $14~/(^|,)ko:K06720(,|$)/{print $1,$8}' retained - >other
cut -d' ' -f1 other|sort -u|wc -l
grep 48Sr2_1756395_2 other|sort -u|wc -l
