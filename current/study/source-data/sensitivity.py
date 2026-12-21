"""Refit after excluding all training-eligible species, including non-carriers."""
from pathlib import Path
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent/'regions'
def read(n):return pd.read_table(root/n,float_precision='round_trip')
a=read('predictions.tsv')
t=read('traits.tsv.gz').set_index('genome')
s=read('training-sites.tsv.gz').set_index('genome').loc[t.index]
b=read('benchmarks.tsv').query('strength')
f=read('families.tsv.gz').set_index('family').members

data=read('disjoint.tsv')
rows=[]
for (r,k),frame in data.groupby(['region','key']):
  train=s[k+r].values>=10
  g=pd.factorize(t.stratum)[0]
  cov=t[['completeness','contamination','size']].values
  def fit(x,use):
   group=g[use];X=x[use]
   if min(X.sum(),(~X).sum())<5 or len(set(group[X])&set(group[~X]))<3:return np.nan
   v=np.column_stack([X,cov[use],y[use]])
   total=np.zeros((g.max()+1,5));np.add.at(total,group,v)
   v-=total[group]/np.bincount(group)[group,None]
   return np.linalg.lstsq(v[:,:4],v[:,4],rcond=None)[0][0]

  for d in frame.itertuples():
   x=t.index.isin(f[d.family].split(','))
   sign=a.loc[(a.key==k)&(a.region==r)&(a.family==d.discovery),'hit'].item()
   for exact in [0,1]:
    y=t[k+r+str(exact)].values
    for filt in [0,1]:
     eligible=np.isfinite(y)&(~t.flag.values if filt else True)
     slope=fit(x,eligible&~train)*sign
     if not exact and not filt:np.testing.assert_allclose(slope,d.new_species,atol=1e-8)
     rows.append([r,k,d.discovery,d.hit,exact,filt,slope])
z=pd.DataFrame(rows,columns='region key family hit exact filtered slope'.split())
for key,q in z.groupby(['region','exact','filtered']):
 h=q[q.hit].slope.dropna()
 v=q.pivot(index=['key','family'],columns='hit',values='slope').dropna()
 print(key,len(h),sum(h>0),h.median(),'matched',len(v),(v>0).sum().tolist(),v.median().tolist())
e=read('effects.tsv.gz').query('exact and filtered and overlap==0')
for r,q in e.groupby('region'):print('no shared leader',r,q.before.count(),(q.before>0).sum())
# Conditional comparison among genes with the same transporter domain labels.
root=root.parent
a=read('sulp.tsv')
assert len(a)==454 and a.g.nunique()==197 and a.groupby('f').hit.sum().tolist()==[1,87]
pred=[]
for order,test in a.groupby('order'):
 train=a[a.order!=order]
 fields=['product','cog','ko']
 freq=train.groupby(fields,as_index=False).hit.mean().rename(columns={'hit':'estimate'})
 v=test.merge(freq,on=fields,how='left',validate='m:1').fillna({'estimate':train.hit.mean()})
 for genome,d in v.groupby('g'):
  if d.hit.sum()!=1:continue
  best=d[d.estimate==d.estimate.max()]
  focal=d[d.f]
  pred.append([order,best.hit.mean(),focal.hit.mean(),best.hit.sum(),len(best)])
p=pd.DataFrame(pred,columns='order label family correct ties'.split())
print('SulP',len(p),p.order.nunique(),p.groupby('order')[['label','family']].mean().mean(),p.query('ties==1').correct.sum())
# Subtract all flagged reads before forming the mapped denominator.
d=read('carrier-input.tsv.gz')
flags=read('flagged.tsv.gz').set_index('sample_id').loc[d.sample_id]
species=read('species.tsv.gz').set_index('mag')
assert set(flags)==set(species.index[species.flag]) and flags.shape[1]==387
d['clean']=d.denominator-flags.sum(axis=1).values
assert d.clean.min()>0
m=pd.read_table(root/'membership.tsv.gz',index_col=0)
w=d.query('batch_status=="complete" and sample_id!="F45PRr3"').copy()
rows=[]
for r in read('priority.tsv').itertuples():
 ids=m.index[(m[r.cooc_group]==1)&~species.loc[m.index].flag]
 w['share']=w[ids].sum(axis=1)
 w['mapped']=w.share/w.clean
 w['scaled']=w.share*w.extract_dna
 def paired(t):
  h=t.groupby(['site','trip','batch','compartment'])[['share','mapped','scaled']].mean()
  return h.xs('RootAdjacent',level=3),h.xs('Deep' if r.variable=='RD' else 'Surface',level=3)
 l,b=paired(w)
 diff=(l.mapped-b.mapped).dropna().groupby(level=[0,1]).mean().groupby(level=0).mean()
 l,b=paired(w[w.extract_dna>0])
 ratio=np.log2(l.where(l>0)/b.where(b>0)).dropna().groupby(level=[0,1]).mean()
 z=ratio.groupby(level=0).mean()
 rows.append([r.cooc_group,r.variable,len(ratio),len(z),*z.median(),len(diff),100*diff.mean()])
out=pd.DataFrame(rows,columns='id contrast visits sites share mapped scaled all_sites root_excess'.split())
print(out.round(3).to_string(index=False))
out.to_csv(root/'paired.tsv',index=False,sep='\t')
# Same exclusion in both panels. The all-carrier reference includes all mapped reads.
groups={}
for k in ['L','other','Donly','Conly']:
 groups[k]=species.index[species[k].eq(1)&~species.flag]
for name,k in [('D','M90'),('C','M11'),('M108','M108')]:
 groups[name]=m.index[(m[k]==1)&~species.loc[m.index].flag]
rows=[]
for threshold in [1,.5]:
 v=w[w.clean>=w.denominator*(1-threshold)].copy()
 print(threshold,'libraries removed',len(w)-len(v))
 for name,ids in groups.items():
  v['y']=100*v[ids].sum(axis=1)/v.clean
  h=v.groupby(['site','trip','batch','compartment']).y.mean()
  diff=(h.xs('Deep',level=3)-h.xs('RootAdjacent',level=3)).dropna().groupby(level=[0,1]).mean().groupby(level=0).mean()
  ci=np.quantile(diff.values[np.random.default_rng(20261216).integers(len(diff),size=(10000,len(diff)))].mean(axis=1),[.025,.975])
  rows.append([name,len(ids),threshold,len(diff),diff.mean(),diff.median(),*ci])
o=pd.DataFrame(rows,columns='group n threshold sites mean median low high'.split())
print(o.round(4).to_string(index=False))
o.to_csv(root/'adjusted.tsv',index=False,sep='\t')
