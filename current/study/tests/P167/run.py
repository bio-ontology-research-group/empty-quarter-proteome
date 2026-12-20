from Bio import SeqIO
from collections import defaultdict,Counter
from pathlib import Path
import sys,subprocess
P=Path('../P066')
pilot=sys.argv[1]=='pilot'
rows=[x.split() for x in open(P/'calls.tsv')]
rep=sorted(i for i,p,o,k,s in rows if k=='1')
seq={r.id:str(r.seq) for r in SeqIO.parse(P/'all.fa','fasta') if not r.id.startswith('rev')}
ids=['ref','WP_006170362.1',rep[0]] if pilot else list(seq)
s=str(SeqIO.read(P/'ref.a2m','fasta').seq)
pos=[265,269,333]
def offsets(s):return [j for j,c in enumerate(s) if c.isalpha()]
cols=[sum(not c.islower() for c in s[:offsets(s)[n-1]+1]) for n in pos]
h=open(P/'sbt.hmm').readlines()
for c in cols:
 j=28+3*(c-1)
 t=h[j].split()
 assert int(t[0])==c
 print(c,t[22])
 h[j]=' '.join(t[:1]+h[26].split()+t[21:])+'\n'
Path('mask.hmm').write_text(''.join(h))
with open('in.fa','w') as f:
 for i in ids:print('>'+i,seq[i],'>rev'+i,seq[i][::-1],sep='\n',file=f)
subprocess.run('hmmsearch --cut_ga --cpu 1 --seed 42 --tblout hits ../P066/sbt.hmm in.fa'.split(),stdout=subprocess.DEVNULL,check=True)
assert {l.split()[0] for l in open('hits') if not l.startswith('#')}==set(ids)
def align(model):
 a=defaultdict(str);p=defaultdict(str);rf=''
 for l in subprocess.check_output(['hmmalign',model,'in.fa'],text=True).splitlines():
  t=l.split()
  if l.startswith('#=GC RF '):rf+=t[-1]
  elif l.startswith('#=GR'):p[t[1]]+=t[-1]
  elif len(t)==2 and not l.startswith('#'):a[t[0]]+=t[1]
 idx=[j for j,c in enumerate(rf) if c=='x']
 return {i:[offsets(a[i]).index(j) if a[i][j].isupper() and p[i][j] in '89*' else None for j in [idx[c-1] for c in cols]] for i in ids}
a,b=align(P/'sbt.hmm'),align('mask.hmm')
m={r.id:str(r.seq) for r in SeqIO.parse(P/'ind.aln','fasta')}
mc=[offsets(m['structure'])[n-1] for n in pos]
calls={}
for i in ids:
 u=m['structure' if i=='ref' else i]
 assert u.replace('-','').upper()==seq[i]
 z=offsets(u)
 calls[i]=''.join(seq[i][x] if x!=None and x==y and z[x]==j else '?' for x,y,j in zip(a[i],b[i],mc))
assert calls['ref']=='ERR'
if pilot:print(calls);quit()
with open('results.tsv','w') as f:
 for i in ids:print(i,calls[i],a[i],b[i],sep='\t',file=f)
def stats(g):
 ss=[calls[i] for i in g]
 print(len(g),sum('?' not in x for x in ss),[Counter(x[j] for x in ss) for j in range(3)])
 for best in [False,True]:
  e,r,t=[sum(x[j]==c or (x[j]=='?' and best==(j==2)) for x in ss) for j,c in enumerate('ERR')]
  print(best,t/len(g),(t-(e+r)/2)/len(g))
stats(rep);stats([x[0] for x in rows])
for ph in sorted(set(x[1] for x in rows)):
 print(ph);stats([i for i,p,o,k,s in rows if k=='1' and p!=ph])
