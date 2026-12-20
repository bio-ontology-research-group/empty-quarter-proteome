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
def delta(x,y):return (x*y).sum(1).mean()-x.mean(0)@y.mean(0)
I=np.eye(3)
assert delta(I[:2],I[:2])==.5 and delta(I[:2],I[1::-1])==-.5 and delta(I[:2],I[[0,0]])==0
R=[str(r.seq) for r in SeqIO.parse('landmarks.fa','fasta')]
assert choose(R[1],R[:3])[0].argmax()==1
D=pd.read_table('../P053/targets').merge(pd.read_table('../P052/copies.tsv').query('hit==1'),on=['gene_n','g','f'],validate='1:1')
assert len(D)==216
S={}
for col,path in [('gene','corrected/members.gz'),('gene_n','../P053/members.gz')]:
 want=set(D[col])
 for r in SeqIO.parse(gzip.open(path,'rt'),'fasta'):
  if r.id in want and len(r.seq):
   h=r.description.split(' # ')
   s=str(r.seq).removesuffix('*')
   assert r.id not in S and 3*(len(s)+1)==int(h[2])-int(h[1])+1
   S[r.id]=s if 'partial=00' in h[-1] and set(s)<=set(aa) else ''
 print(col,len(want-set(S)))
rows=[]
for g,d in D.groupby('g'):
 for r in d.itertuples():
  x,y=S.get(r.gene,''),S.get(r.gene_n,'')
  valid=len(y)>=300 and all(.5<=len(s)/len(t)<=2 for s,refs in [(x,R[:3]),(y,R[3:])] for t in refs)
  scores=[]
  if valid:
   for s,refs in [(x,R[:3]),(y,R[3:])]:
    v,b=choose(s,refs)
    valid &= (v==v.max()).sum()==1
    scores.extend([*v,*b])
  rows.append([g,r.order,r.gene,r.family,r.f,len(x),len(y),valid]+scores+[np.nan]*(12-len(scores)))
 if 'pilot' in sys.argv:print(rows);quit()
z=pd.DataFrame(rows,columns='g order gene family focal nx ny valid'.split()+[k+str(j) for k in ['x','bx','y','by'] for j in range(3)])
z.to_csv('scores.csv',index=False)
z=z[z.groupby('g').valid.transform('all')].copy()
def calc(d,k):
 v=d[[k+str(j) for j in range(3)]].values
 if k.startswith('b'):v=-v
 m=v==v.max(axis=1,keepdims=True)
 return m/m.sum(axis=1,keepdims=True)
def summary(d):
 x,bx,y,by=[calc(d,k) for k in ['x','bx','y','by']]
 return [d.order.iloc[0],len(d),int(all((v.sum(0)>0).sum()>1 for v in [x,y])),(x*y).sum(1).mean(),delta(x,y),delta(bx,by)]
def evaluate(z):
 t=pd.DataFrame([ [g]+summary(d) for g,d in z.groupby('g') if len(d)>=2],columns='g order n varies agreement excess baseline'.split())
 print(t.groupby('order').agg({'n':['size','sum'],'varies':'sum'}))
 return t
t=evaluate(z)
if t.varies.sum()<15 or t[t.varies==1].order.nunique()<4:print('STOP');quit()
def report(t,name):
 t.to_csv(name+'.csv',index=False)
 o=t.groupby('order')[['agreement','excess','baseline']].mean()
 print(o,o.mean(),[o.drop(i).excess.mean() for i in o.index])
report(t,'primary')
report(evaluate(z[~z.focal].sort_values('gene').drop_duplicates(['g','family'])),'residual')
