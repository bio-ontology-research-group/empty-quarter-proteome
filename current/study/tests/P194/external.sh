set -eo pipefail
awk '$9<=1e-5 && 10*($6-$5+1)>=7*$3{if($1=="N"&&$5<=30)n[$2]=$12;else if($1=="trim"&&($2 in n)&&n[$2]==$12)print ">"$2"\n"$12;else exit 1}' query.tsv >external.fa
hmmsearch --cut_ga --domtblout ext.dom ../P193/pf.hmm external.fa >ext.out
grep -v '^#' ext.dom
grep '^>' external.fa|cut -c2- >accessions
grep -Ff accessions ../../../analysis/revision/discovery/raw/cog-24.cog.csv >annotations || test $? = 1
cat annotations
