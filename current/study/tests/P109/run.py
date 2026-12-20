import pandas as pd,numpy as np,gzip,sys
print(sys.version,pd.__version__,np.__version__)
d='../../../analysis/sorting_draft/inputs/'
rng=np.random.default_rng(109)
T=pd.read_table('../P105/model.tsv',index_col=0).rename(columns={'x':'C'})
with gzip.open(d+'og_by_species.tsv.gz','rt') as f:
 ids=next(l for l in f if l.startswith('F38Dr3__single_SemiBin_96::F38Dr3_87927_42\t')).strip().split('\t')[2].split(',')
T['x']=T.index.isin(ids).astype(int)
T=T.join(pd.read_table(d+'genome_traits.tsv',index_col=0)[['gc_pct']]).join(pd.read_table(d+'q4_species_pref.tsv',index_col=0)[['prev','km_odd','km_even','km_odd_nsite','km_even_nsite']])
T['lp']=np.log(T.prev)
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
 if len(t)==3581:assert abs(stat-6.277)<.001
 blocks=np.array([d[i].T@d[i] for i in t.groupby('order').indices.values()])
 print(len(blocks),np.quantile(fit(np.einsum('ij,jkl->ikl',rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),5000),blocks)),[.025,.975]))
w=rng.normal(size=(30,4))
for v in [0,50]:
 y=np.c_[w,w[:,0]*v+w[:,1]]
 assert abs(fit(y.T@y)-v)<1e-8
print(pd.crosstab(T.x,T.C))
model(T)
s=T[T.C==0]
i=s[(s.groupby('stratum').x.transform('nunique')>1)&s.order.ne('missing')]
print(len(s),s.x.sum(),i.x.sum(),i.order.nunique())
assert s.x.sum()>=60 and i.x.sum()>=30 and i.order.nunique()>=10
model(s)
def est(g,out='km_all',extra=[]):
 a=g[['x','completeness','contamination','size']+extra+[out]]
 a=(a-a.groupby(g.stratum).transform('mean')).to_numpy()
 return np.linalg.lstsq(a[:,:-1],a[:,-1],rcond=None)[0][0]
print('drop',np.quantile([est(s[s.order!=k]) for k in s.order.unique()],[0,1]))
print('GC prev',est(s,'km_all',['gc_pct','lp']))
for k in ['km_odd','km_even']:
 g=s[s[k+'_nsite']>=10]
 print(k,len(g),g.x.sum(),est(g,k))
T.to_csv('sample.tsv',sep='\t')
groups=[(j,(T.C.iloc[j]==0).sum()) for j in T.groupby(['stratum','x']).indices.values() if T.C.iloc[j].nunique()>1]
print('movable',sum(len(j)*T.x.iloc[j[0]] for j,m in groups))
z=[]
for _ in range(1000):
 mask=T.C.to_numpy(copy=True)==0
 for j,m in groups:
  mask[j]=False;mask[rng.choice(j,m,replace=False)]=True
 z.append(est(T[mask]))
print('thinning',np.quantile(z,[.025,.5,.975]))
