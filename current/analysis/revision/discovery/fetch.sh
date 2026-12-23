#!/bin/bash
# restartable: fetch the 24 run archives from the public SRA bucket and check their size
cd /scratch/project/k10018/work/negev-rna-20261223
tail -n+2 PRJEB52014.tsv | cut -f1 | xargs -n1 -P6 bash -c '
f=sra/$1.sra; [ -s $f.ok ] && exit 0
u=https://sra-pub-run-odp.s3.amazonaws.com/sra/$1/$1
n=$(curl -sI $u | tr -d "\r" | awk "tolower(\$1)==\"content-length:\"{print \$2}")
for i in 1 2 3 4 5; do curl -sSf -C - -o $f $u && break; sleep 20; done
[ "$(stat -c %s $f)" = "$n" ] && echo $n > $f.ok || echo "SIZE FAILED $1"
' _
echo FETCH_END $(ls sra/*.ok | wc -l)
