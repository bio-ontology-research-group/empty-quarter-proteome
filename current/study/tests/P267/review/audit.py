import pandas as pd,numpy as np,gzip
from Bio import SeqIO
from Bio.Align import substitution_matrices
from Bio import pairwise2
from functools import cache
def tsv(f):return pd.read_csv(f,sep='\t',keep_default_na=False)
T=tsv('../analysis/sorting_draft/inputs/taxonomy_r232.tsv').set_index('genome')
A=tsv('tests/P258/calls.tsv')
B=tsv('tests/P260/calls.tsv')
R=dict(zip(B[B.pair==1].neighbor,B[B.pair==1].family))
S={r.id:str(r.seq) for test in (258,260) for r in SeqIO.parse(gzip.open(f'tests/P{test}/members.gz','rt'),'fasta') if len(r.seq)>0}
F={a:b for a,b,*_ in [s.split() for s in open('tests/P254/controls.tsv')]}
def g(x):return x.split('::')[0]
def cl(x):return T.loc[g(x),'canonical_gtdb_r232_classification'].split(';')[2]
X={g(x.gene):x.gene for x in A.itertuples() if x.group=='rows' and x.pair and x.family=='F31Dr2__self_SemiBin_169::F31Dr2_574798_2'}
M=[]
v=open('tests/P028/panel').read().split()[2]
for c in A.itertuples():
 y=c.gene
 if c.strict and not c.vkor and g(y) in X:
  x=X[g(y)]
  t=T.loc[g(y)]
  o=t.canonical_gtdb_r232_classification.split(';')[3]
  refs=[z for z in R if len(cl(z))>3 and cl(z)!=cl(y) and R[z] not in [v,F[y]] and S[z] not in [S[x],S[y]]]
  assert len(cl(y))>3 and len(set(R[z] for z in refs))>=3
  M.append((o,g(y),x,y,refs,t.checkm_completeness>=90 and t.contamination<5))
print(len(M),len(set(r[1] for r in M)),len(set(r[0] for r in M)),len(R),len(set(R.values())),flush=True)
assert len(set(r[0] for r in M))>=10 and len(set(r[1] for r in M))>=20
D=dict(substitution_matrices.load('BLOSUM62'))
@cache
def seq(a,b):
 return pairwise2.align.globalds(a,b,D,-10,-1,score_only=True)
def score(a,b):return seq(a,b)/np.sqrt(seq(a,a)*seq(b,b))
def vec(a):return np.array([a.count(c)/len(a) for c in 'ACDEFGHIKLMNPQRSTVWY']+[np.log(len(a))])
@cache
def triple(a,b):return score(a,b),score(a,b[::-1]),-np.linalg.norm(vec(a)-vec(b))
assert triple('GIDML','GIDML')[0]==1>triple('GIDML','GIDML')[1]
def run(drop=''):
 rows=[]
 for o,h,x,y,refs,hq in M:
  def best(q):return np.max([triple(S[q],S[z]) for z in refs if R[z]!=drop],axis=0)
  rows.append((o,h,hq,*((np.sign(best(x)-best(y))+1)/2)))
 return pd.DataFrame(rows,columns='order genome hq aln rev comp'.split())
def mean(d):return d.groupby(['order','genome'])[['aln','rev','comp']].mean().groupby('order').mean().mean()
d=run()
print(d,mean(d),mean(d[d.hq]))
for f in sorted(set(R.values())):print('omit',f,mean(run(f)).values)
for o in sorted(set(d.order)):print('omit',o,mean(d[d.order!=o]).values)
