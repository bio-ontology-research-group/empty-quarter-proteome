set -eo pipefail
export LC_ALL=C
c=../../../analysis/revision/order/raw/cluster.gz
gzip -dc ../P043/members.gz | awk '/^>/ && NF>1 {print substr($1,2),($0~/partial=00/)}' > genes
gzip -dc "$c" | awk 'NR==FNR{g=$1;sub(/_[0-9]+$/,"",g);split($1,v,"_");for(i=-1;i<=1;i++)a[g"_"(v[length(v)]+i)]=1;next} $2 in a' genes - > local
gzip -dc "$c" | awk 'NR==FNR{a[$1]=1;next} $1 in a' local - > hits
python3 check.py
