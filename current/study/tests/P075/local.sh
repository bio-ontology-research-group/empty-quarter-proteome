set -eo pipefail
export LC_ALL=C
cd tests/P075
src=../../../analysis/revision/order/raw/cluster.gz
gzip -dc "$src" | awk 'NR==FNR{a[$1];next} $1 in a' ids - >hits
gzip -dc "$src" | awk 'NR==FNR{sub(/_[0-9]+$/,"",$2);a[$2];next} {s=$2;sub(/_[0-9]+$/,"",s);if(s in a) print $2}' hits - |gzip >positions.gz
