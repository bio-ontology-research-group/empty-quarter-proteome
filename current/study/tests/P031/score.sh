set -eu
sha256sum -c freeze
gzip -dc PF*.gz > models
hmmsearch --cut_ga --domtblout pilot.tsv models pilot.fa >pilot.log
awk '!/^#/{if($1~/P10547/ && $5~/PF01551/) n++;else exit 1}END{if(n!=1)exit 1}' pilot.tsv
gzip -dc members.gz|awk '!/^>/||NF>1' >real.fa
python3 - <<'PY'
from Bio import SeqIO
with open('reverse.fa','w') as f:
 for s in SeqIO.parse('real.fa','fasta'):print('>rev'+s.id,s.seq[::-1],sep='\n',file=f)
PY
cat real.fa reverse.fa >all.fa
hmmsearch --cut_ga --domtblout hits.tsv models all.fa >hits.log
awk '!/^#/{c[$5]++;if($1~/^rev/)exit 1}END{for(k in c)print k,c[k]}' hits.tsv
