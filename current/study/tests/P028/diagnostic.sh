set -eu
gzip -dc pf.gz >model
cat full.fa ends.fa q.fa >targets.fa
hmmsearch --cpu 2 --cut_ga --domtblout domains model targets.fa >hmm.log
awk '!/^#/{print $1,$3,$4,$8,$16,$17,$18,$19}' domains >detected
cut -d' ' -f1 detected|sort -u|awk '/^[NCLS]_/{a[substr($1,1,1)]++;next}{a["query"]++}END{for(k in a) print k,a[k]}'
