import pandas as pd,numpy as np
print(pd.__version__,np.__version__)
T=pd.read_table('../P105/model.tsv',index_col=0).join(pd.read_table('flags.tsv',index_col=0).drop(columns='order'))
T['expanded']=T.old|T.added
T['domain']=T.domain|T.old
assert len(T)==3581 and T.groupby('stratum').order.nunique().max()==1
assert len(set(T[T.old].order)&set(T[T.added].order)-{'missing'})>=5 and T[T.added&T.order.isin(T[T.old].order)].shape[0]>=30
rng=np.random.default_rng(174)
for t in [T,T.query('completeness>=90 and contamination<=5')]:
 groups=t.groupby('order').indices
 n=len(groups);w=rng.multinomial(n,np.full(n,1/n),2000)
 out=[]
 for k in ['old','expanded','domain']:
  v=t.groupby('stratum')[k].nunique()
  o=t[t.stratum.isin(v[v>1].index)].order.nunique()
  assert o>=10
  z=t[[k,'completeness','contamination','size','km_all']].astype(float)
  a=(z-z.groupby(t.stratum).transform('mean')).to_numpy()
  M=a.T@a
  def solve(m):return np.linalg.solve(m[...,:4,:4],m[...,:4,4,None])[...,0]
  b=solve(M)
  se=np.sqrt(np.linalg.inv(M[:4,:4])[0,0]*(M[-1,-1]-M[-1,:4]@b)/(len(t)-len(v)-4))
  stat=b[0]/se
  if k=='old' and t is T:assert abs(stat+6.68)<.005
  blocks=np.stack([a[ix].T@a[ix] for ix in groups.values()])
  bs=solve(np.einsum('ij,jkl->ikl',w,blocks))[:,0]
  print(k,len(t),t[k].sum(),o,n,b[0],stat,np.quantile(bs,[.025,.975]))
  out.append((b[0],bs))
 print('change',out[1][0]-out[0][0],np.quantile(out[1][1]-out[0][1],[.025,.975]))
