"""Refit after excluding all training-eligible species, including non-carriers."""
from pathlib import Path
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
def read(n):return pd.read_table(root/n,float_precision='round_trip')
a=read('predictions.tsv')
t=read('traits.tsv.gz').set_index('genome')
s=read('training-sites.tsv.gz').set_index('genome').loc[t.index]
b=read('benchmarks.tsv').query('strength')
f=read('families.tsv.gz').set_index('family').members
rows=[]
for k in ['RS','RD','DS']:
 w=read(k+'.tsv.gz')
 for r in ['west','middle']:
  outside=w.loc[w.region!=r,t.index].mean().values
  inside=w.loc[w.region==r,t.index].mean().values
  train=s[k+r].values>=10
  y=t[k+r+'0'].values
  test=np.isfinite(y)
  keep=test&~train
  print(k,r,sum(test&train),sum(test),sum(keep))
  g=pd.factorize(t.stratum)[0]
  cov=t[['completeness','contamination','size']].values
  def fit(x,use):
   group=g[use];X=x[use]
   if min(X.sum(),(~X).sum())<5 or len(set(group[X])&set(group[~X]))<3:return np.nan
   v=np.column_stack([X,cov[use],y[use]])
   total=np.zeros((g.max()+1,5));np.add.at(total,group,v)
   v-=total[group]/np.bincount(group)[group,None]
   return np.linalg.lstsq(v[:,:4],v[:,4],rcond=None)[0][0]
  for d in a[(a.key==k)&(a.region==r)].itertuples():
   for name in [d.family]+b.loc[(b.key==k)&(b.region==r)&(b.family==d.family),'comparison'].tolist():
    x=t.index.isin(f[name].split(','))
    def top(m):
     j=np.flatnonzero(x&(m*d.hit>0))
     return j[np.argsort(-m[j]*d.hit,kind='stable')[:3]]
    ii=top(inside)
    overlap=len(set(ii)&set(top(outside)))
    before=fit(x,test)*d.hit
    if name==d.family:np.testing.assert_allclose(before,d.signed,atol=1e-7)
    rows.append([r,k,d.family,name,name==d.family,overlap,(train&test&x).sum(),(test&x).sum(),before,fit(x,keep)*d.hit])
z=pd.DataFrame(rows,columns='region key discovery family hit overlap shared eligible all_species new_species'.split())
z.to_csv(root/'disjoint.tsv',sep='\t',index=False)
for r,u in z.groupby('region'):
 for hit,p in u.groupby('hit'):
  q=p[p.overlap==0]
  print(r,hit,len(p),len(q),(q.shared/q.eligible).median(),sum(q.all_species>0),p.new_species.count(),(p.new_species>0).sum(),q.new_species.count(),(q.new_species>0).sum())
 v=u.pivot(index=['key','discovery'],columns='hit',values='new_species').dropna()
 print('both',r,len(v),(v>0).sum().to_dict(),pd.crosstab(v[True]>0,v[False]>0))
