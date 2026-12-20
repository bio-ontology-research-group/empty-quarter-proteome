set -eo pipefail
python3 prepare.py
hmmsearch --cpu 5 --cut_ga --domtblout all.dom ../P043/fas.hmm both.fa >/dev/null
awk '!/^#/&&$19-$18>=79 {print $1}' all.dom|sort -u >called
awk 'NR==FNR{a[$1]=1;next} /^>/{keep=substr($1,2) in a} keep' called both.fa >hits.fa
hmmsearch --cpu 2 --max --cut_ga --domtblout confirm.dom ../P043/fas.hmm hits.fa >/dev/null
awk '!/^>/||!/^>rev/{if(/^>/)keep=!/^>rev/;if(keep)print} /^>rev/{keep=0}' ../P043/all.fa >ref.fa
test "$(grep -c '^>' ref.fa)" = 177
blastp -version
blastp -query hits.fa -subject ref.fa -evalue 1e-5 -outfmt '6 qseqid sseqid qlen slen length nident gaps evalue' -out sim
