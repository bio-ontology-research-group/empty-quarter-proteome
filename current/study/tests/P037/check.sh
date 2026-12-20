set -eo pipefail
p=../analysis/sorting_draft/inputs
python3 --version
sha256sum "$p"/{og_by_species.tsv.gz,taxonomy_r232.tsv,excl_pass90.txt}
zgrep -F '::V60PRr2_1357267_35' "$p"/og_by_species.tsv.gz |cut -f3|tr , '\n' >tests/P037/carriers
awk -F '\t' 'FILENAME==ARGV[1]{a[$1]=1;next} FILENAME==ARGV[2]{b[$1]=1;next} !($1 in b){split($4,x,";"); if(x[6]!="g__")print x[6],($1 in a)}' tests/P037/carriers "$p"/{excl_pass90.txt,taxonomy_r232.tsv}|sort -u|cut -d' ' -f1|uniq -d
