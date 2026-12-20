import pandas as pd,numpy as np
rng=np.random.default_rng(132)
def coef(m):
 return np.linalg.solve(m[...,:4,:4],m[...,:4,4:])[...,0,0]
def centered(z):
 v=z[['x','size','completeness','contamination','RD_all']]
 return (v-v.groupby(z.family).transform('mean')).to_numpy()
def model(z):
 u=centered(z)
 blocks=np.stack([u[i].T@u[i] for i in z.groupby('order').indices.values()])
 n=len(blocks)
 boot=coef(np.einsum('ij,jkl->ikl',rng.multinomial(n,np.full(n,1/n),2000),blocks))
 loo=coef(blocks.sum(0)-blocks)
 b=coef(u.T@u)
 print(n,'orders',b,'CI',np.quantile(boot,[.025,.975]),'LOO',min(loo),max(loo))
 return b,np.quantile(boot,.975)
for k in ('original','batch'):
 z=pd.read_table(k+'.tsv')
 print(k)
 full,_=model(z)
 keep=z.group.isin(['absent','selected']).to_numpy(copy=True)
 b,hi=model(z[keep])
 print('ratio',b/full,'passes',b<full/2 and hi<0)
 c=z[z.group.isin(['selected','other'])]
 med=c.length.median()
 groups=[(g.index.to_numpy(),sum(g.group=='selected')) for _,g in c.groupby(['family',c.completeness>=90,c.length>med]) if g.group.nunique()>1]
 print('length',med,'movable',sum(len(i) for i,n in groups),'excluded movable',sum(len(i)-n for i,n in groups))
 vals=[]
 for _ in range(1000):
  mask=keep.copy()
  for i,n in groups:
   mask[i]=False
   mask[rng.choice(i,n,replace=False)]=True
  u=centered(z[mask])
  vals.append(coef(u.T@u))
 print('thinning',np.quantile(vals,[.025,.5,.975]))
