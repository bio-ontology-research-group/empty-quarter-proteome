"""Exploratory paired contrast. Only evaluate after all libraries arrive."""
import pandas as pd,numpy as np
from pathlib import Path
from scipy import sparse
def test(d,blocks):
 # Locations weighted equally. Joint sign flips preserve covariance across families.
 v=d.groupby(blocks).sum().to_numpy().ravel()/len(d)
 rng=np.random.default_rng(20261221)
 stat=v.sum()
 if len(v)<=17:
  null=(2*((np.arange(2**len(v))[:,None]>>np.arange(len(v)))&1)-1)@v
  p=(null>=stat-1e-14).mean()
 else:
  null=rng.choice([-1,1],(99999,len(v)))@v
  p=(1+(null>=stat-1e-14).sum())/100000
 return len(v),stat,p
def run():
 p=pd.read_table('results/candidate_pairs.tsv').set_index('block')
 e=pd.read_table('results/exclusions.tsv').set_index('genome')
 f=pd.read_table('results/families.tsv').set_index('family')
 z=pd.read_table('results/strict.tsv',header=None)
 pres=pd.crosstab(z[0],z[1]).reindex(index=e.index,columns=list(f.index)+list(f.control),fill_value=0)
 def depth(k):
  t=pd.read_table('abundance/'+k+'.tsv').set_index('genome')
  assert t.index.is_unique and set(t.index)==set(e.index)
  return (t.aligned_bases/t.length).where(t.breadth_bases/t.length>=.1,0).reindex(e.index)
 a=pd.DataFrame({k:depth(k) for k in list(p.run_root)+list(p.run_bulk)}).T
 a.to_csv('results/depth.tsv',sep='\t')
 result=[]
 for what,mask in [('full',np.ones(len(e),bool)),('no_ani95',e.no_detected_match),('distinct_label_only',e.distinct_label)]:
  b=a.loc[:,mask]
  b=b.div(b.sum(axis=1),axis=0)
  t=b@pres.loc[mask]
  root=t.loc[p.run_root].set_axis(p.index);bulk=t.loc[p.run_bulk].set_axis(p.index)
  for subset,keep in [('all',p.index==p.index),('no_discrepancy',p.index!='86.37167_41.16806'),('arid',p.site_root=='AR'),('hyper',p.site_root=='HR')]:
   ix=p.index[keep&root.notna().all(axis=1)&bulk.notna().all(axis=1)]
   if len(ix)<15:continue
   changes=root.loc[ix]-bulk.loc[ix]
   ok=((root.loc[ix]+bulk.loc[ix])>0).sum()>=15
   xy=np.array([list(map(float,x.split('_'))) for x in ix])
   for mode in ['marker','minus_control']:
    d=changes[f.index].mul(f.direction)
    valid=ok[f.index].copy()
    if mode=='minus_control':
     valid &= ok[f.control].values
     d-=changes[f.control].set_axis(f.index,axis=1).mul(f.direction)
    d=d.loc[:,valid]
    if d.empty:continue
    values=d.mean()
    d.to_csv('results/'+what+'-'+subset+'-'+mode+'.tsv',sep='\t')
    for deg in [1,2]:
     blocks=pd.Series(['_'.join(map(str,row)) for row in np.floor(xy/deg)],index=ix)
     n,stat,prob=test(d.mean(axis=1),blocks)
     result.append([what,subset,mode,deg,len(ix),n,len(values),sum(values>0),sum(values<0),stat,prob])
 out=pd.DataFrame(result,columns='genomes subset contrast degrees pairs blocks eligible positive negative mean_difference one_sided_p'.split())
 out.to_csv('results/contrasts.tsv',sep='\t',index=False)
 print(out.head())
if __name__=='__main__':run()
