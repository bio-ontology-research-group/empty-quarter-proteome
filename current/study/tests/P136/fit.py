import pandas as pd,numpy as np,scipy,sys
from scipy.sparse import load_npz
from pathlib import Path
print(sys.version,pd.__version__,np.__version__,scipy.__version__)
def fit(x,y,w):
 return np.linalg.solve((x.T*w)@x,(x.T*w)@y)[0]
x=np.column_stack([np.ones(5),np.arange(5)])
for a in [0,2]:assert np.isclose(fit(x,a+x[:,1],np.ones(5)),a)
print('pilot passed')
p=Path('../../../analysis/sorting_draft/inputs')
z=pd.read_table('../P133/panel.tsv',index_col=0)
assert len(z)==1287 and z.x.sum()==148
z=z[z.family.str.startswith('f__')&z.order.str.startswith('o__')].copy()
m=pd.read_table(p/'mag_index.tsv').set_index('mag_id').loc[z.index].mag_index
a=load_npz(p/'sample_by_mag_coverm_relative_abundance.npz').tocsc()[:,m.values].toarray().astype(float)
s=pd.read_table(p/'design.tsv',low_memory=False).set_index('sample_id')
def positive(a):
 n=(a>0).sum(axis=0)
 return np.log10(np.where(a>0,a,1)).sum(axis=0)/np.where(n,n,np.nan)
test=positive(np.array([[0,1,1],[0,100,0]]))-positive(np.ones((1,3)))
assert np.allclose(test,[np.nan,1,0],equal_nan=True)
print("paired pilot passed")
rows=[]
cols=['size','completeness','contamination','y','control']
for u in pd.read_table('../P133/units.tsv').itertuples():
 d,b,r=[a[s.loc[h.split(','),'sample_index'].astype(int).values] for h in (u.D,u.S,u.R)]
 def avg(v):return np.log10(v+1e-6).mean(0)
 assert np.isfinite(np.vstack([d,b,r])).all() and np.vstack([d,b,r]).min()>=0
 t=z.assign(y=positive(d)-positive(r),control=avg(d)-avg(r),site=u.site,visit=u.visit,batch=u.batch)
 t=t.dropna(subset=["y"])
 rows.append(t[t.groupby('family').x.transform('nunique')==2])
df=pd.concat(rows)
print('sites orders families carriers absent',df.site.nunique(),df.order.nunique(),df.family.nunique(),*[df[df.x==i].index.nunique() for i in [1,0]])
assert df.site.nunique()>=15 and df.order.nunique()>=15 and df[df.x==1].index.nunique()>=60
k=['site','visit','batch','order','family']
v=df.groupby(k+['x'])[cols].mean().unstack()
q=(v.xs(1,axis=1,level=1)-v.xs(0,axis=1,level=1)).reset_index()
q.to_csv('cells.tsv',sep='\t',index=False)
X=np.column_stack([np.ones(len(q)),q[cols[:3]]])
y=q.y.to_numpy()
w=np.ones(len(q))
print('cells raw adjusted',len(q),y.mean(),fit(X,y,w))
print('control',fit(X,q.control.to_numpy(),w),'sets',len(q[k[:3]].drop_duplicates()))
rng=np.random.default_rng(136)
blocks=[]
for key in ['site','order']:
 idx,names=pd.factorize(q[key],sort=True)
 blocks.append((idx,len(names)))
 loo=[fit(X,y,(idx!=i).astype(float)) for i in range(len(names))]
 print(key,min(loo),max(loo))
def draw(i,n):return np.bincount(rng.integers(n,size=n),minlength=n)[i]
bs=[];bad=0
while len(bs)<2000:
 wt=draw(*blocks[0])*draw(*blocks[1])
 try:
  if np.linalg.matrix_rank(X[wt>0])<4: raise np.linalg.LinAlgError
  bs.append(fit(X,y,wt))
 except np.linalg.LinAlgError:
  bad+=1
  assert bad<=105
print('invalid',bad,'interval',np.quantile(bs,[.025,.975]))
np.savetxt('boot.tsv',bs)
