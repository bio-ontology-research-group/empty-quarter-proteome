set -eu
zcat ../../literature/P010/profile.gz > pf.hmm
awk -F '\t' 'NR==FNR{if($1~/936860_23$/&&$3==1)a[$2];next}/^>/{p=substr($0,2) in a}p' ../P008/map.tsv ../P008/eq.fa > eq.fa
awk -F '\t' 'NR==FNR{if($1~/936860_23$/)a[$2];next}/^>/{p=substr($0,2) in a}p' ../P008/retained.tsv ../P008/ng.fa > ng.fa
for x in eq ng; do
grep -c '^>' $x.fa
hmmsearch --cpu 1 --noali --cut_ga --domtblout $x.dom pf.hmm $x.fa >$x.log
awk '!/^#/{n++;if(($17-$16+1)>=0.8*$6)k++} END{print n,k}' $x.dom
done
