set -eo pipefail
export LC_ALL=C
awk '$4==0{sub(/\r$/,"",$5);print $5}' ../P196/matched.tsv|sort -u >controls
test $(wc -l <controls) = 224
gzip -dc members.gz|awk 'NR==FNR{a[$1]=1;next} /^>/{split(substr($1,2),b,"::");ok=(b[1] in a && /;partial=00;/);id=$1;next} ok{sub(/\*$/,"");if(/^[ACDEFGHIKLMNPQRSTVWY]+$/)print id"\n"$0;ok=0}' controls - > independent.fa
hmmsearch --cpu 4 -T 22 --domT 22 --domtblout independent.dom ../P043/fas.hmm independent.fa >/dev/null
awk '!/^#/&&$19>=$18+79{print $1}' independent.dom|sort -u >direct
awk 'NR==FNR{a[$1]=1;next} /^>/{keep=substr($1,2) in a} keep' direct independent.fa >direct.fa
gzip -dc ../P043/members.gz|awk 'NF>1||!/^>/' >indref.fa
blastp -query direct.fa -subject indref.fa -seg no -comp_based_stats 0 -evalue 0.01 -outfmt '6 qseqid qlen slen pident qseq sseq' >ind.blast
python3 verify.py
