import gzip,sys,collections
from pathlib import Path
import pandas as pd,numpy as np
from types import SimpleNamespace
print(sys.version,pd.__version__,np.__version__)
root=Path('../../../analysis/sorting_draft')
a=SimpleNamespace(d=root/'inputs',stratum='family')
src=(root/'habitat_markers.py').read_text()
exec(src[src.index('T = pd.read_csv'):src.index('rows, cols, ogs')])
m='V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2'
ids=set(open('../P041/ids').read().split())
with gzip.open(a.d/'og_by_species.tsv.gz','rt') as f:
 assert ids==set(next(l for l in f if l.startswith(m+'\t')).strip().split('\t')[2].split(',')) and len(ids)==660
def flags(f,k):
 s=k.split(',')
 return ['ko:K06718' in s,'ko:K00836' in s,f==m and 'ko:K06720' in s]
assert all(flags(m,'ko:K06718,ko:K00836,ko:K06720'))
assert not any(flags('other','ko:K067180,ko:K06720'))
z={g:[0]*5 for g in ids}
for l in gzip.open('../P041/bins.gz','rt'):
 r=l.split('\t'); k=r[13]; u=z[r[0]]
 u[3]+=1;u[4]+=int('ko:' in k)
 if 'K067' in k or 'K00836' in k:
  for i,v in enumerate(flags(r[7],k)):u[i]+=v
Z=pd.DataFrame.from_dict(z,orient='index',columns=list('ABCnk')).sort_index()
assert Z.n.min()>0 and (Z.C>0).sum()==637 and Z.C.sum()==667
Z.to_csv('bins.tsv',sep='\t')
T=T.join(P[['km_all','km_all_nsite']]).join(Z)
T=T[(T.km_all_nsite>=10)&np.isfinite(T.km_all)&T.completeness.notna()&~T.index.isin(open(a.d/'excluded_genomes.txt').read().split())]
T['x']=T.index.isin(ids).astype(int)
T['keep']=T[['A','B','C']].gt(0).all(axis=1)|T.x.eq(0)
T['order']=T.order.fillna('missing')
print(T.groupby(['x','keep']).size())
assert T.groupby('stratum').order.nunique().max()==1
V=T[T.keep].groupby('stratum').x.nunique()
o=T[T.stratum.isin(V[V>1].index)].order.nunique()
print(o,'informative orders')
T[['stratum','order','completeness','contamination','size','x','km_all','keep']].to_csv('model.tsv',sep='\t')
assert (~T.keep).sum()>=30 and T[T.keep].x.sum()>=100 and o>=10
