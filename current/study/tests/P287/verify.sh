set -eo pipefail
export LC_ALL=C
awk -F'\t' 'NR==FNR{if($24=="True" && $19=="False"){a[$2]=1;h[$2]=$23};next} $1 in a && $8!=f && $14~/K00405/{print $1,h[$1],$5-$4+1,$14,$15;b[$1]=1} END{print length(a),length(b)}' f="$(cat ../P044/ids)" ../P062/results.tsv <(gzip -dc ../P062/genes.gz)
