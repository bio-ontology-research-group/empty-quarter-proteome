import pandas as pd,numpy as np,gzip,sys,Bio,itertools
from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
from functools import cache
print(sys.version,Bio.__version__,pd.__version__,np.__version__)
a=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
D=pd.read_table('../P053/targets').set_index('gene_n')
S={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(gzip.open('../P053/members.gz','rt'),'fasta') if r.id in D.index and 'partial=00' in r.description}
assert len(S)==len(D)==216
@cache
def raw(x,y):return a.score(S[x],S[y])
def score(x,y):return raw(x,y)/np.sqrt(raw(x,x)*raw(y,y))
B=pd.read_table('../P052/bins.gz',header=None,usecols=[0,1,2,5,6,7],keep_default_na=False)
K=set(zip(B[0],B[1],B[2]))
P={}
for g,c,i,s,id,fam in B[B[6].isin(D.index)].values:
 j=1 if s=='+' else -1
 Y=(g,c,i-j)
 P[id]=(Y,(g,c,i-2*j),(g,c,i+j))
F=B.set_index([0,1,2])[7].to_dict()
def ok(x):return all(k in K for k in P[x])
def fam(x):return F[P[x][0]]
def coverage(L):
 print(len(L),len(set(k for row in L for k in row[:2])),len(set(k for row in L for k in row[2:4])),len(set(row[2:4] for row in L)))
rows=[[] for _ in range(4)]
for (g,d),(h,e) in itertools.combinations(D.groupby('g'),2):
 o,p=sorted([d.order.iloc[0],e.order.iloc[0]])
 if o==p:continue
 x,=d[d.f].index
 y,=e[e.f].index
 r=(g,h,o,p,x,y)
 rows[0].append(r)
 if not ok(x) or not ok(y):continue
 rows[1].append(r)
 t=score(x,y)
 C=[(abs(score(u,v)-t),u,v) for u in d[~d.f].index for v in e[~e.f].index if ok(u) and ok(v) and fam(u)==fam(v) and fam(u) not in ('','-')]
 if not C:continue
 rows[2].append(r)
 diff,u,v=min(C)
 if diff<=.05:rows[3].append(r+(u,v,t,score(u,v)))
for L in rows:coverage(L)
z=pd.DataFrame(rows[-1],columns='g h o p x y u v focal control'.split())
print(z.groupby(['o','p']).size())
z.to_csv('matches.csv',index=False)
