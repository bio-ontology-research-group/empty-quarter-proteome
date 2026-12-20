"""Recompute all weighted results via partial sums of squares and scipy adjustment."""
from run import HERE,initialise,rpm,simulate,COV,PairModel,distances
import numpy as np,pandas as pd,tempfile
from pathlib import Path
from scipy.stats import false_discovery_control,t
with tempfile.TemporaryDirectory(dir=Path.home()/'tmp') as td:
 cohort,_=initialise(Path(td))
 T,P,X,names,mi,trees=rpm.load_inputs(cohort)
T['size']=np.log10(T.size_bp*100/T.completeness)
xp=X[[mi[m] for m in P.index]]
data=pd.read_table(HERE/'pair_baseline_sensitivity.tsv').fillna(-1)
assert len(data)==732
sim={(-1,1):(P,{})}
for n in [0,30,100,300]:
 for r in range(1,31 if n==0 else 11):sim[n,r]=simulate(P,xp,trees,n,1.,r)
for k in rpm.VARS:
 base=PairModel(T,P,X,mi,trees,k)
 a,b=base.a,base.b
 dist=distances(trees,a,b)
 assert np.min(dist)>1.e-12
 z=np.column_stack([np.ones(len(a)),T.loc[a,COV].values-T.loc[b,COV].values])
 x=(X[[mi[m] for m in a]]-X[[mi[m] for m in b]]).tocsc().astype(float)
 x.eliminate_zeros()
 j=np.flatnonzero(x.getnnz(axis=0)>=5)
 x=x[:,j]
 for name,w in [('published',np.ones(len(a))),('brownian',1/dist),('brownian_plus_tip_noise',1/(dist+np.median(dist)))]:
  zw=z.T*w
  proj=np.linalg.solve(zw@z,zw)
  ss=x.power(2).T@w-((x.T@zw.T)*(x.T@proj.T)).sum(axis=1)
  valid=ss>1e-8
  for u in data[(data.contrast==k)&(data.method==name)].itertuples():
   h,truth=sim[u.nplant,u.replicate]
   y=h.loc[a,base.col].to_numpy(float)-h.loc[b,base.col].to_numpy(float)
   e=y-z@(proj@y)
   xy=(x.T@(w*e))[valid]
   df=len(y)-5
   stat=xy*np.sqrt(df/np.maximum(ss[valid]*np.dot(e*w,e)-xy**2,1.e-25))
   probs=2*t.sf(abs(stat),df)
   assert np.isfinite(probs).all(),(k,name,u,np.isfinite(y).sum(),len(y),np.isfinite(stat).sum(),y.dtype)
   passed=false_discovery_control(probs)<.05
   ids=j[valid][passed]
   ref=dict(zip(*truth[k])) if truth else {}
   assert (len(ids),sum(ref.get(i,0)*s>0 for i,s in zip(ids,stat[passed])))==(u.calls,u.true_signed),u
 print(k,'checked',flush=True)
