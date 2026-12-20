"""Recompute how many selected null associations survive site resampling."""
from pathlib import Path
import pandas as pd,numpy as np
o=Path(__file__).parent
d=pd.concat([pd.read_table(o/'stability'/f'd{i:03}.tsv') for i in range(101)],ignore_index=True)
key=['simulation','key','family']
v=pd.read_table(o/'verified.tsv')
assert v.triple.sum()*101==len(d) and not d.duplicated(key+['draw']).any()
m=d.pivot(index=key,columns='draw',values='returned')
assert m[0].all() and not m.isna().any().any()
hit=m.drop(columns=0).sum(axis=1)
assert (hit.sort_index()==d[d.draw!=0].groupby(key).returned.sum().sort_index()).all()
out=v.copy();out['stable']=[int((hit.loc[(int(r.run[1:]),r.contrast)]>=90).sum()) if r.triple else 0 for r in v.itertuples()]
assert (out.stable<=out.triple).all()
out.to_csv(o/'by_draw.tsv',sep='\t',index=False)
hit.to_csv(o/'site_counts.tsv',sep='\t',header=['draws_returned'])
print(out.groupby('run').stable.sum(),out.groupby('contrast').stable.agg(['min','median','max']))
rows=[]
def desc(x):return f'{np.median(x):g} ({min(x)}--{max(x)})'
for k,label in [('RS','Root-adjacent vs surface'),('RD','Root-adjacent vs subsurface'),('DS','Subsurface vs surface'),('km','Transect'),('total','All associations')]:
 a=out[out.contrast==k] if k!='total' else out.groupby('run')[['both','triple','matched','stable']].sum()
 rows.append(' & '.join([label]+[desc(a[c]) for c in ('both','triple','matched','stable')])+r' \\')
(o/'stability.tex').write_text('\n'.join(rows)+'\n')
