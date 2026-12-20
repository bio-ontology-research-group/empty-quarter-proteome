import pandas as pd,numpy as np
T=pd.read_table('model.tsv',index_col=0)
Z=pd.read_table('bins.tsv',index_col=0)
rng=np.random.default_rng(105)
def centered(t):
 a=t[['x','completeness','contamination','size','km_all']]
 return (a-a.groupby(t.stratum).transform('mean')).to_numpy()
def fit(a):
 return np.linalg.solve(a[...,:4,:4],a[...,:4,4,None])[...,0,0]
def model(t):
 d=centered(t)
 a=d.T@d
 b=fit(a)
 df=len(t)-t.stratum.nunique()-4
 stat=b*np.sqrt(df/(np.linalg.inv(a[:4,:4])[0,0]*(a[-1,-1]-a[-1,:4]@np.linalg.solve(a[:4,:4],a[:4,-1]))))
 print(len(t),b,stat)
 if len(t)==3581:assert abs(stat-9.162)<.001
 blocks=np.array([d[i].T@d[i] for i in t.groupby('order').indices.values()])
 print(len(blocks),np.quantile(fit(np.einsum('ij,jkl->ikl',rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),2000),blocks)),[.025,.975]))
model(T);model(T[T.keep])
C=T[T.x==1].join(Z)
p=C.k/C.n
strata=[(g.index,g.keep.sum()) for _,g in C.groupby(['stratum',C.completeness>=90,p>=p.median()]) if g.keep.nunique()>1]
print('movable',sum(len(g) for g,n in strata),'median',p.median())
res=[]
for j in range(1000):
 mask=T.keep.to_numpy(copy=True)
 for g,n in strata:
  i=T.index.get_indexer(g)
  mask[i]=False;mask[rng.choice(i,n,replace=False)]=True
 d=centered(T[mask]);res.append(fit(d.T@d))
print(np.quantile(res,[.025,.5,.975]))
