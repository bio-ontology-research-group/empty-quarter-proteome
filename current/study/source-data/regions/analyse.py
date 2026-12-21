"""Reproduce the regional contributor comparisons from site differences and species preferences."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def read(name):return pd.read_table(root/name,float_precision='round_trip')
D=read('predictions.tsv')
T=read('traits.tsv.gz').set_index('genome')
F=read('families.tsv.gz').set_index('family').members
B=read('controls.tsv.gz')
assert T.index.is_unique and F.index.is_unique and len(D)==826
g=pd.factorize(T.stratum)[0]
C=T[['completeness','contamination','size']].values
def slope(x,y,keep):
 i=keep&np.isfinite(y)
 u=x[i];v=g[i]
 if min(u.sum(),len(u)-u.sum())<5 or len(set(v[u])&set(v[~u]))<3:return np.nan
 V=np.column_stack([C[i],u,y[i]])
 ng=np.bincount(v)
 for j in range(5):V[:,j]-=np.bincount(v,V[:,j])[v]/ng[v]
 return np.linalg.lstsq(V[:,:4],V[:,4],rcond=None)[0][-1]
rng=np.random.default_rng(20261220)
def draws(n):
 z=np.zeros((200,n));z[np.arange(200)[:,None],rng.random((200,n)).argsort(axis=1)[:,:5]]=1
 return z
results=[];controls=[];lengths=[]
for k in ['RS','RD','DS']:
 site=read(k+'.tsv.gz')
 for r in ['west','middle']:
  sel=site.region.eq(r)
  vin=site.loc[sel,T.index].values;vout=site.loc[~sel,T.index].values
  I,O=draws(len(vin)),draws(len(vout))
  local=vin.mean(0);outside=vout.mean(0)
  pool=B[(B.region==r)&(B.key==k)].set_index('family')
  idx=pool.index;nc=pool.carriers.values;tt=pool.t.values
  alt={s:np.flatnonzero((pool.hit.values==0)&(tt*s>0)) for s in [-1,1]}
  for t in D[(D.region==r)&(D.key==k)].itertuples():
   orient=t.hit
   j=idx.get_loc(t.family)
   assert pool.hit.iloc[j]==orient
   c=alt[orient]
   c=c[abs(np.log(nc[c]/nc[j]))<=np.log(1.1)]
   for strength in [False,True]:
    if strength:c=c[abs(np.log(tt[c]/tt[j]))<=np.log(1.1)]
    if not len(c):continue
    cost=abs(np.log(nc[c]/nc[j]))+strength*abs(np.log(tt[c]/tt[j]))
    l=c[cost.argmin()]
    controls.append([k,r,t.family,strength,idx[l],t.signed>0,pool.agree.iloc[l]])
   ids=T.index.get_indexer(F[t.family].split(','))
   assert min(ids)>=0
   x=np.zeros(len(T),bool);x[ids]=True
   a=vin[:,ids]*orient;b=vout[:,ids]*orient
   te=((1-I)@a).clip(0)
   den=te.sum(1)
   assert (den>0).all()
   def fraction(mat):
    z=np.argpartition(mat,-3,axis=1)[:,-3:]
    return ((np.take_along_axis(te,z,1)*(np.take_along_axis(mat,z,1)>0)).sum(1)/den).mean()
   nearby,far=fraction(I@a),fraction(O@b)
   for filtered in [False,True]:
    keep=~T.flag.values if filtered else np.ones(len(x),bool)
    def leaders(m):
     v=np.flatnonzero(x&keep&(m*orient>0))
     return v[np.argsort(-m[v]*orient,kind='stable')]
    inside=leaders(local);out=leaders(outside)
    if not filtered:
     for size in (1,3,5,10):
      lengths.append([r,k,t.family,size,min(len(inside),len(out))>=size,len(set(inside[:size])&set(out[:size])),t.signed>0,t.test_hit==orient])
    ii=inside[:3];oo=out[:3]
    v=local*orient*(x&keep)
    pos=v.clip(0)
    mask=keep.copy();mask[ii]=False
    for exact in [False,True]:
     y=T[k+r+str(int(exact))].values
     before=slope(x,y,keep)*orient;after=slope(x,y,mask)*orient
     if not (exact or filtered):np.testing.assert_allclose(before,t.signed,atol=1e-7)
     results.append([r,k,t.family,filtered,exact,t.test_hit==orient,','.join(T.index[ii]),','.join(T.index[oo]),len(set(ii)&set(oo)),np.isfinite(y[ii]).sum(),before,after,v.sum(),v.sum()-v[ii].sum(),pos[oo].sum()/pos.sum(),nearby if not filtered else np.nan,far if not filtered else np.nan])
def save(rows,names,file):
 z=pd.DataFrame(rows,columns=names.split());z.to_csv(root/file,sep='\t',index=False)
 return z
R=save(results,'region key family filtered exact recur inside outside overlap eligible before after net residual share nearby far','effects.tsv.gz')
H=save(controls,'key region family strength comparison original agreement','benchmarks.tsv')
L=save(lengths,'region key family size full overlap agree recur','ranks.tsv')
print(H.groupby(['region','strength'])[['original','agreement']].agg(['sum','size']))
print(L[L.full & (L.overlap==0)].groupby(['region','size']).agg({'agree':['size','sum'],'recur':'sum'}))
for name,z in R.groupby(['region','filtered','exact']):
 b=z[(z.net>1e-10)&(z.residual<=1e-10)]
 a=b[(b.before>0)&b.after.notna()]
 print(name,len(z),sum(z.overlap==0),sum(z.net>1e-10),len(b),len(a),sum(a.after>0),z[['share','nearby','far']].median().values)
