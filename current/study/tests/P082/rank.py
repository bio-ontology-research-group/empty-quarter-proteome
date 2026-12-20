import pandas as pd,numpy as np,sys
from Bio import Align,SeqIO,pairwise2
from Bio.Align import substitution_matrices
m=substitution_matrices.load('BLOSUM62')
A=Align.PairwiseAligner(mode='global',substitution_matrix=m,open_gap_score=-11,extend_gap_score=-1)
def score(s,t):return pairwise2.align.globalds(s,t,m,-11,-1,score_only=True) if 'check' in sys.argv else A.score(s,t)
D=pd.read_table('../P053/targets').set_index('gene_n')
D['s']=D.index.map({r.id:str(r.seq) for r in SeqIO.parse('check.fa','fasta')})
D=D[~D.g.isin(D[~D.index.isin(open('dual').read().split())].g)].copy()
D['selfscore']=D.s.map(lambda s:score(s,s))
def freq(s):return np.array([s.count(x) for x in 'ACDEFGHIKLMNPQRSTVWY'])/len(s)
def credit(x,f):return np.array(f)[np.array(x)==max(x)].mean()
assert credit([1,0],[False,True])==0 and credit([1,1],[False,True])==.5
rows=[]
for g,d in D.groupby('g'):
 o=d.order.iloc[0]
 ref=D[D.f&(D.order!=o)]
 assert len(d)>1 and d.f.sum()==1 and len(ref)
 X=[];Y=[]
 for i in d.itertuples():
  x=[];y=[]
  for j in ref.itertuples():
   h=score(i.s,j.s)/np.sqrt(i.selfscore*j.selfscore)
   if h<.90:
    x.append(h);y.append(-np.hypot(np.linalg.norm(freq(i.s)-freq(j.s)),np.log(len(i.s)/len(j.s))))
  X.append(max(x));Y.append(max(y))
 rows.append([g,o,len(d),credit(X,d.f),credit(Y,d.f)])
z=pd.DataFrame(rows,columns='g order n align joint'.split())
print(z.to_string(index=False))
print(z.groupby('order').size(),z.n.sum(),z.groupby('order')[['align','joint']].mean().mean())
