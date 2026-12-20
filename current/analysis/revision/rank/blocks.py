from pathlib import Path
import numpy as np,pandas as pd
p=Path(__file__).resolve().parents[2]
d=pd.read_table(p/'sorting_draft/inputs/design.tsv').groupby('site').transect_km.mean().sort_values()
x=pd.read_table(p/'revision/resampling/transect_resampling_by_draw.tsv.gz').query("gate=='unique'").pivot(index='seed',columns='family',values='hits')
assert len(d)==59 and len(x)==100
m=np.array([np.random.default_rng(710000+i).integers(6,size=6).max()<4 for i in x.index])
print(d.iloc[[0,39,40,58]],m.sum())
q=x.loc[:,x.columns.str.endswith(('360159_21','431454_16','360159_20'))]
print(q.groupby(m).sum().T)
print(x.to_numpy()[m].mean(),x.to_numpy()[~m].mean())
rr=p/'revision/rank'
x0=pd.read_table(rr/'ranked.tsv').query("priority and variable=='km'").family
omit=pd.read_table(rr/'omit.tsv')
assert len(omit)==22*119 and not omit.duplicated(['family','omitted']).any()
pv=omit.pivot(index='omitted',columns='family',values='passes')[x0]
print(pv.sum(axis=1))
draws=np.array([np.random.default_rng(710000+i).integers(6,size=6) for i in x.index])
span=(draws.min(1)<=1)&(draws.max(1)>=4)
assert np.array_equal(m,draws.max(1)<4)
z=x[x0]
ans=pd.DataFrame(dict(support=z.sum(),span=z[span].sum(),span_n=span.sum(),no_east=z[m].sum(),omit_east=pv.loc['(4, 5)'],single=pv.loc[pv.index.str.match(r'^\(\d,\)$')].sum()))
print(ans.to_string())
ans.to_csv(rr/'spatial.tsv',sep='\t')
allrank=pd.read_table(rr/'ranked.tsv')
t=allrank.query("variable=='km'").set_index('family').copy()
t['span']=x.loc[span,t.index].sum()
t['span_n']=span.sum()
t['no_east']=x.loc[m,t.index].sum()
t['span_priority']=t.batch_retained&t.distinct.ge(.9)&t.span.ge(.9*span.sum())
extra=t[t.span_priority&~t.priority]
print(extra[['pfam','span','block_distinct']])
s=set(t[t.span_priority].index)|set(allrank.query("priority and variable!='km'").family)
print(len(s))
assert len(s)==36 and len(extra)==6 and t.loc[t.priority,'span_priority'].all()
t[['span','span_n','no_east','span_priority']].to_csv(rr/'spanning.tsv',sep='\t')
