"""Means and medians on the same batch-paired sites, retaining zero carrier shares."""
from pathlib import Path
import pandas as pd,numpy as np
root=Path(__file__).resolve().parent
def read(n):return pd.read_table(root.parent/n)
d=read('carrier-input.tsv.gz')
s=read('species.tsv.gz').set_index('mag')
u=read('membership.tsv.gz').set_index('mag') if 'mag' in read('membership.tsv.gz').columns else pd.read_table(root.parent/'membership.tsv.gz',index_col=0)
rows=[]
for cutoff in [0,.10,.25]:
 w=d[(d.batch_status=='complete')&(d.denominator>=cutoff)&(d.sample_id!='F45PRr3')]
 for label in ['all','filtered']:
  include=u.index if label=='all' else u.index[~s.loc[u.index].flag]
  for k,key in list(read('priority.tsv')[['cooc_group','variable']].itertuples(index=False,name=None))+[('ordered','RD')]:
   genes=include[s.loc[include].L.eq(1)] if k=='ordered' else include[u.loc[include,k].eq(1)]
   y=w[genes].sum(axis=1)
   z=pd.DataFrame({'mapped':100*y/w.denominator,'total':100*y})
   g=z.groupby([w.site,w.trip,w.batch,w.compartment]).mean()
   m=(g.xs('Deep' if key=='RD' else 'Surface',level=3)-g.xs('RootAdjacent',level=3)).dropna().groupby(level=[0,1]).mean().groupby(level=0).mean()
   rows.append([k,key,cutoff,label,len(m),*m.mean(),*m.median()])
a=pd.DataFrame(rows,columns='id contrast threshold cohort sites mean_mapped mean_total median_mapped median_total'.split())
a.to_csv(root/'mapping.tsv',sep='\t',index=False)
print(a.query('contrast=="RD" and id in ["M108","M90","M11","ordered"] and (threshold==0 or (id=="ordered" and threshold==.25))').round(3).to_string(index=False))
