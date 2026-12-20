set -eu
zcat ../../literature/P088/PF*.gz >models
awk '/^NTSEQ/{exit} f{printf "%s",$1} /^AASEQ/{print ">PA2152";f=1} END{print ""}' ../../literature/P088/PA2152 >ref
python3 - <<'PY'
from Bio import SeqIO
import gzip
a=list(SeqIO.parse(gzip.open('seq/members.gz','rt'),'fasta'))
assert len(a)==93 and {r.id for r in a}==set(open('ids2').read().split()) and all('partial=00;' in r.description for r in a)
p=SeqIO.read('ref','fasta')
assert len(p)==1100
for name,rows in [('pilot',[p]),('all',a)]:
 with open(name+'.fa','w') as f:
  for r in rows: print('>'+r.id,r.seq,'>rev'+r.id,r.seq[::-1],sep='\n',file=f)
PY
for n in pilot all;do
 hmmsearch --max --cut_ga --domtblout $n.dom models $n.fa >$n.log
 awk '!/^#/{print $1,$3,$4,$14,$18,$19}' $n.dom >$n.hits
 if test $n = pilot;then cat pilot.hits;grep -Eq '^PA2152 .* (Mak_N_cap|APH)' pilot.hits;fi
done
