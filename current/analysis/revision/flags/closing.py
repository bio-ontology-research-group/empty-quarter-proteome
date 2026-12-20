from pathlib import Path
import pandas as pd
d=Path(__file__).resolve().parent
c=pd.read_table(d/'campaign.tsv')
strict=c[c[['sq_odd','tq_odd','rq_odd']].max(axis=1)<.01]
assert len(strict)==321 and strict.testable_even.sum()==260 and strict.replicated.sum()==36
assert strict.query("variable=='km'").replicated.sum()==30
m=pd.read_table(d.parent/'biology/results/all_marker_calls.tsv.gz').query("variable!='km'")
old=set(m[m.analysis=='original'].family)
z=m[(m.analysis=='same_batch')&~m.family.isin(old)].copy()
assert z.family.nunique()==246
for half in ('odd','even'):
 w=d/half
 x=pd.read_table(w/'screen.tsv.gz',index_col=0)
 y=pd.read_table(w/'tree.tsv.gz',index_col=0)
 z[half]=False
 for k in ('RS','RD','DS'):
  v=z[z.variable==k]
  r=pd.read_table(w/f'robust_{k}.tsv.gz',index_col=0)
  good=set(x[x['q_'+k]<.05].index)&set(y[y['q_'+k]<.05].index)&set(r[r.q<.05].index)
  for i,t in v.iterrows():
   if t.family in good:
    z.at[i,half]=all(a*t.screen_t>0 for a in [x.at[t.family,'t_'+k],y.at[t.family,'t_'+k],r.at[t.family,'t']])
print(len(z),z[z.odd].family.nunique(),z[z.even].family.nunique(),z[z.odd&z.even].family.nunique())
z.to_csv(d/'matched_only.tsv',sep='\t',index=False)
q=z.merge(c,on=['family','variable'],how='left')
assert (q.odd==(q.screen_odd*q.screen_t>0)).all()
assert not (q.odd&q.replicated.eq(True)).any()
assert set(strict[strict.family.str.endswith(('360159_21','431454_16'))].replicated)=={True}
