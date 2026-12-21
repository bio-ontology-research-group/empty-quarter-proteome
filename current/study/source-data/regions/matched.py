"""Resample within regional stratum and carrier status for each restricted design."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def read(n):return pd.read_table(root/n,float_precision='round_trip')
t=read('traits.tsv.gz').set_index('genome')
s=read('training-sites.tsv.gz').set_index('genome').loc[t.index]
tax=read('genera.tsv').set_index('genome').loc[t.index].genus
strata=pd.factorize(t.stratum)[0]
cov=t[['completeness','contamination','size']].values
f=read('families.tsv.gz').set_index('family').members
p=read('predictions.tsv').set_index(['region','key','family'])
data=read('transfer.tsv').query('hit and species==species')
assert data.region.eq('west').all()
rng=np.random.default_rng(20261221)
ranks=rng.random((500,len(t)))
rows=[]
for k in ['RS','RD']:
 for mode in ['species','carrier_genus']:
  slopes=[]
  for row in data[data.key.eq(k)].dropna(subset=[mode]).itertuples():
   x=t.index.isin(f[row.family].split(','))
   train=s[k+'west'].values>=10
   y=t[k+'west1'].values
   pool=np.isfinite(y)&~t.flag.values
   keep=pool&~train
   if mode=='carrier_genus':
    keep &= ~(x & tax.isin(tax[x&train&tax.str.len().gt(3)]).values)
   cells=2*strata+x
   blocks=[]
   for cell in np.unique(cells[keep]):
    ids=np.flatnonzero(pool&(cells==cell))
    obs=ids[keep[ids]]
    blocks.append(np.vstack([obs,ids[np.argsort(ranks[:,ids],axis=1)[:,:len(obs)]]]))
   idx=np.hstack(blocks)
   assert np.all(cells[idx]==cells[idx[0]])
   group=strata[idx[0]]
   start=np.r_[0,np.flatnonzero(np.diff(group))+1]
   sizes=np.diff(np.r_[start,len(group)])
   v=np.column_stack([x,cov,y])[idx]
   means=np.add.reduceat(v,start,axis=1)/sizes[None,:,None]
   v-=np.repeat(means,sizes,axis=1)
   gram=v.transpose(0,2,1)@v
   sign=p.loc[('west',k,row.discovery),'hit']
   beta=np.linalg.solve(gram[:,:4,:4],gram[:,:4,4:])[:,0,0]*sign
   np.testing.assert_allclose(beta[0],getattr(row,mode),atol=1e-8)
   slopes.append(beta)
  v=np.array(slopes)
  for stat,vals in [('count',(v>0).sum(0)),('median',np.median(v,axis=0))]:
   rows.append([k,mode,len(v),stat,vals[0],*np.quantile(vals[1:],[.025,.5,.975])])
a=pd.DataFrame(rows,columns='key exclusion n statistic observed low median high'.split())
a.to_csv(root/'matched.tsv',sep='\t',index=False)
print(a.to_string(index=False))
