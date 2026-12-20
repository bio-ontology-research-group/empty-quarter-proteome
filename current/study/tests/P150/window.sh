set -euo pipefail
export LC_ALL=C
t=tests/P150
gzip -dc ../analysis/revision/order/raw/cluster.gz | awk 'NR==FNR{if($1~/^V17/)g[$2]=$7;next}{split($2,a,"::");if(a[1] in g)print $2,g[a[1]],($1=="V17PRr1__single_SemiBin_50::V17PRr1_1106080_1")}' tests/P149/carriers.tsv - > $t/ids
python3 $t/window.py >$t/windows
awk '{a[$2];if($3==6){b[$2];k++}}END{print NR,length(a),k,length(b)}' $t/windows
