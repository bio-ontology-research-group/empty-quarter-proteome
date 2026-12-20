import csv,gzip,subprocess
from Bio import Align,SeqIO
from Bio.SeqUtils import seq1
ref=seq1(''.join(''.join(l.split()[4:]) for l in open('../../literature/P047/1N5W.pdb') if l.startswith('SEQRES') and l.split()[2]=='B'))
assert ref[384:391]=='AYRCSFR'
align=Align.PairwiseAligner(mode='global',substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
open('ref.fa','w').write('>B\n'+ref+'\n')
def run(name,seq):
 with open(name+'.fa','w') as f:
  for k,s in seq.items():print('>'+k,s,sep='\n',file=f)
 subprocess.run(['blastp','-query','ref.fa','-subject',name+'.fa','-evalue','1e-20','-max_target_seqs','1000','-max_hsps','1','-outfmt','6 sseqid qstart qend sstart qseq sseq evalue','-out',name+'.blast'],check=True)
 result={}
 for line in open(name+'.blast'):
  k,a,b,c,q,s,e=line.split()
  if int(a)>378 or int(b)<398:continue
  j=[i for i,x in enumerate(q) if x!='-'][388-int(a)]
  if '-' in q[j-3:j+4]+s[j-3:j+4]:continue
  i=int(c)+j-s[:j].count('-')
  assert seq[k][i-1]==s[j] and q[j]=='C'
  pos=align.align(ref,seq[k])[0].indices
  g=int(pos[1,pos[0]==387][0])+1
  result[k]=(i,g,s[j] if i==g else '?',s[j-3:j+4])
 return result
p=run('pilot',dict(self=ref,changed=ref[:387]+'A'+ref[388:],reverse=ref[::-1]))
print(p)
assert p['self'][2]=='C' and p['changed'][2]=='A' and 'reverse' not in p
rows=[(n,r) for n in range(2) for r in csv.DictReader(open('../P047/diag%d.tsv'%n),delimiter='\t') if r['status']=='ok' and r['copies']=='1']
ids={r[k] for n,r in rows for k in ('large','control')}-{'-'}
seq={p.id:str(p.seq) for p in SeqIO.parse(gzip.open('../P047/members.gz','rt'),'fasta') if p.id in ids}
assert len(seq)==567
m=run('targets',seq)
with open('sites.tsv','w') as f:
 w=csv.writer(f,delimiter='\t')
 w.writerow('split order flag role id type local global site flank'.split())
 for n,r in rows:
  for k,t in [('large','type'),('control','ctrltype')]:
   if r[k]!='-':w.writerow([n,r['order'],r['flagged'],k,r[k],r[t],*m.get(r[k],(0,0,'?','-'))])
