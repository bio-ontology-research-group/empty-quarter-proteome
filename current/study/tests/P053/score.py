from load_data import *
from Bio import Align
from Bio.Align import substitution_matrices
import numpy as np,sys,Bio
from functools import lru_cache
print(sys.version,Bio.__version__,pd.__version__,np.__version__)
a=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
@lru_cache(None)
def selfscore(s):return a.score(s,s)
def norm(s,t):return a.score(s,t)/np.sqrt(selfscore(s)*selfscore(t))
def freq(s):return np.array([s.count(x) for x in aa])/len(s)
def credit(x,f):
 win=x==x.max()
 return f[win].mean()
assert norm('ACD','ACD')==1 and credit(np.array([1,1]),np.array([1,0]))==.5
rows=[]
for g,d in D.groupby('g'):
 o=d.order.iloc[0]
 ref=D[D.f&(D.order!=o)]
 X=np.array([[[norm(s,t),-abs(len(s)-len(t)),-np.linalg.norm(freq(s)-freq(t)),-np.hypot(np.linalg.norm(freq(s)-freq(t)),np.log(len(s)/len(t)))] for t in ref.s] for s in d.s])
 for lim in [.9,.8]:
  Y=X.copy()
  Y[X[:,:,0]>=lim]=-np.inf
  best=Y.max(axis=1)
  assert np.isfinite(best).all()
  if 'pilot' in sys.argv:print(d.f.values,best)
  rows.append([g,o,lim,len(d),(X[:,:,0]>=lim).sum(),1/len(d),*[credit(x,d.f.values) for x in best.T]])
 if 'pilot' in sys.argv:break
z=pd.DataFrame(rows,columns='g order limit k dropped chance align length comp joint'.split()).set_index('g')
if 'pilot' in sys.argv:print(z);quit()
z.to_csv('results.csv')
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col='genome')
z['genus']=z.index.map(t.canonical_gtdb_r232_classification.str.split(';').str[5])
assert z.genus.notna().all()
for lim,q in z.groupby('limit'):
 print(lim,len(q),q.dropped.sum(),q.genus.nunique(),q['align'].sum())
 cols=['chance','align','length','comp','joint']
 m=q.groupby('order')[cols].mean()
 print(m,m.mean(),(m['align'].sum()-m['align'])/4)
 print(q.groupby(['order','genus'])[cols].mean().groupby(level=0).mean().mean())
 h=q.loc[q.index.intersection(t[(t.checkm_completeness>=90)&(t.contamination<=5)].index)]
 print(len(h),h.groupby('order')[cols].mean(),h.groupby('order')[cols].mean().mean())
