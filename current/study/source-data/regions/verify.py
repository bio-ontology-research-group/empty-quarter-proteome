"""Check counts by joining the exported carrier names to regional predictions."""
from pathlib import Path
import pandas as pd,numpy as np
root=Path(__file__).resolve().parent
def read(n):return pd.read_table(root/n)
p=read('predictions.tsv')
r=read('effects.tsv.gz')
q=read('ranks.tsv')
b=read('benchmarks.tsv')
for region in ['west','middle']:
 west=region=='west'
 a=r[(r.region==region)&~r.filtered&~r.exact].merge(p,on=['family','key','region'],validate='one_to_one')
 assert len(a)==413
 disjoint=np.array([set(i.split(',')).isdisjoint(o.split(',')) for i,o in zip(a.inside,a.outside)])
 assert (disjoint==(a.overlap==0)).all()
 assert (disjoint.sum(),(a.signed[disjoint]>0).sum(),(a.test_hit[disjoint]==a.hit[disjoint]).sum())==(239,236,29 if west else 61)
 assert (a.before>0).sum()==(409 if west else 408)
 assert (a.net>1e-10).sum()==(347 if west else 353)
 c=a[(a.net>1e-10)&(a.residual<=1e-10)]
 d=c[(c.before>0)&c.after.notna()]
 assert [len(c),len(d),sum(d.after>0)]==([42,39,39] if west else [68,60,59])
 y=b[(b.region==region)&b.strength]
 assert [len(y),y.original.sum(),y.agreement.sum()]==([363,359,357] if west else [377,372,375])
 print(region,len(a),len(c),len(d),a[['nearby','far']].median().to_dict())
print('Regional checks passed')
u=read('disjoint.tsv')
for region in ['west','middle']:
 w=region=='west'
 v=u[u.region==region]
 z=v[v.hit]
 assert (z.new_species.count(),(z.new_species>0).sum())==((202,155) if w else (68,51))
 a=v.pivot(index=['key','discovery'],columns='hit',values='new_species').dropna()
 assert [len(a),sum(a[True]>0),sum(a[False]>0)]==([105,84,79] if w else [18,17,13])
 q=z[z.overlap==0]
 assert round(100*(q.shared/q.eligible).median(),1)==(82.1 if w else 93.3)
 v=v[(v.overlap==0)&~v.hit]
 assert [len(v),sum(v.all_species>0)]==([207,204] if w else [185,184])
m=read('mapping.tsv')
assert len(m)==90
for cohort,expected in [('all',1.106),('filtered',.525)]:
 x=m[(m.id=='ordered')&(m.threshold==0)&(m.cohort==cohort)]
 assert x.sites.item()==41 and round(x.mean_mapped.item(),3)==expected
print('Exclusion and mapping checks passed')
