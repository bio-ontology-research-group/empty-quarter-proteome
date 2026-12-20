set -eu
sha256sum -c freeze
python3 prepare.py
blastp -seg yes -evalue 0.001 -query pilot.q -subject pilot.fa -outfmt 6 >pilot.tsv
awk 'END{exit !(NR==1 && $2=="original" && $3==100)}' pilot.tsv
test $(grep -c True$'\r' pairs.tsv) -ge 5
blastp -seg yes -query q.fa -subject ends.fa -outfmt '6 qseqid sseqid pident length qcovhsp evalue bitscore qstart qend sstart send' >hits.tsv
awk 'NR==FNR{if(/^>/)id=substr($1,2);else len[id]=length($1);next} $4>=50 && 2*($9-$8+1)>=len[$1] && $6<=.01/length(len)' q.fa hits.tsv >pass.tsv
wc -l hits.tsv pass.tsv
cut -f2 pass.tsv|sort -u|cut -c1|sort|uniq -c
