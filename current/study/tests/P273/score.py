import sys,gzip,Bio,pandas as pd,numpy as np
from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
from functools import cache
print(sys.version,Bio.__version__,pd.__version__,np.__version__)
a=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
aa='ACDEFGHIKLMNPQRSTVWY'
@cache
def features(s):return np.array([s.count(x)/len(s) for x in aa]+[np.log(len(s))])
def choose(s,refs):
 v=np.array([a.score(s,t)/np.sqrt(a.score(s,s)*a.score(t,t)) for t in refs])
 b=np.array([np.linalg.norm(features(s)-features(t)) for t in refs])
 return v,b
from eligible import d,compare
R={r.id[-4:]:str(r.seq) for r in SeqIO.parse('refs.fa','fasta')}
refs=[R[k] for k in '3806 5447 6405 0748 4376 7130'.split()]
def diff(x):return max(x[:3])-max(x[3:])
def score(s):
 a.mode='global'
 v,b=choose(s,refs)
 a.mode='local'
 return diff(v),diff(-b),diff(choose(s,refs)[0])
def win(x,y):return .5+.5*np.sign(x-y)
assert score(refs[0])[0]>0>score(refs[-1])[0] and win(1,1)==.5
S={}
for r in SeqIO.parse(gzip.open('corrected/members.gz','rt'),'fasta'):
 if r.id in set(d.gene) and len(r.seq):
  h=r.description.split(' # ')
  s=str(r.seq).removesuffix('*')
  assert r.id not in S and 3*(len(s)+1)==int(h[2])-int(h[1])+1==d.loc[d.gene==r.id,'length'].item()
  S[r.id]=s if 'partial=00' in h[-1] and set(s)<=set(aa) else ''
print('missing',len(d)-len(S),'invalid',list(S.values()).count(''))
p=compare(d[d.gene.map(S).fillna('').ne('')])
assert p.g.nunique()>=12 and p.order.nunique()>=4
if len(sys.argv)>1:p=p[p.g==p.g.min()].copy()
keys=['global','composition','local']
t=pd.DataFrame.from_dict({g:score(S[g]) for g in sorted(set(p.gene_x)|set(p.gene_y))},orient='index',columns=keys)
print('unique',len(t))
for k in keys:p[k]=win(p.gene_x.map(t[k]),p.gene_y.map(t[k]))
def report(p):
 o=p.groupby(['order','g'])[keys].mean().groupby(level=0).mean()
 print(o,o.mean(),(o.sum()-o)/(len(o)-1) if len(o)>1 else '')
report(p)
f=pd.concat([p[['g','family_'+k]].set_axis(['g','f'],axis=1) for k in 'xy']).groupby('f').g.nunique().idxmax()
print(f)
report(p[(p.family_x!=f)&(p.family_y!=f)])
if len(sys.argv)==1:
 t.to_csv('scores.csv')
 p.to_csv('results.csv',index=False)
