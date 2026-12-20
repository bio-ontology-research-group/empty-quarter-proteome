set -eu
zcat PF11066.gz >models
cat myxo.hmm >>models
hmmemit -c models >pilot.fa
hmmsearch --cut_ga --tblout pilot.tbl models pilot.fa >pilot.log
test "$(grep -vc '^#' pilot.tbl)" = 2
python3 - <<'PY'
import gzip
from Bio import SeqIO
with gzip.open('members.gz','rt') as f,open('panel.fa','w') as h,open('core.fa','w') as b,open('query.fa','w') as q:
 next(f)
 for i,r in enumerate(SeqIO.parse(f,'fasta')):
  s=str(r.seq);k='s'+str(i)
  if i==0:
   assert r.id==open('ids').read().strip()
   print('>query',s[:-50],sep='\n',file=q)
  print('>'+k,s,sep='\n',file=h)
  print('>'+k,s[:-50],'>r'+str(i),s[:-50][::-1],sep='\n',file=b)
PY
blastp -query query.fa -subject core.fa -outfmt 6 -max_target_seqs 1000 -evalue 1e-5 -out hits
hmmsearch --cut_ga --domtblout dom models panel.fa >search.log
python3 run.py
