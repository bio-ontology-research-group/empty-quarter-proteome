set -eo pipefail
cd tests/P059
gzip -dc members.gz | awk -F' ' '/^>/{print substr($1,2),$7}' | awk 'NR==FNR{strand[$1]=$2;next} $4=="True"{if(!strand[$5]||!strand[$6]||!strand[$7])exit 1;print strand[$5],strand[$6],strand[$7]}' - pairs.tsv |sort|uniq -c
