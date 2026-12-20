from pathlib import Path
import pandas as pd,numpy as np,sys
d=Path(__file__).resolve().parent
def read(p):return pd.read_table(p,index_col=0)
a=read(d/'rep_contamination_flags.tsv')
b=read(d/'rep_frequency_by_batch.tsv')
u=set(a.index[a.flag_any])|set(b.index[b.flag])|set((d/'orphan_sub_reps.txt').read_text().split())|set(read(d/'trip4_genus_mag_matches.tsv').index)
assert len(u)==387 and u==set((d/'mag_exclusion_union.txt').read_text().split())
h=pd.read_table(d.parent/'rank/ranked.tsv')
s={}
for scenario in sys.argv[1:] or ('remove','score','odd','even'):
 o=d/scenario
 x=read(o/'screen.tsv.gz')
 y=read(o/'tree.tsv.gz')
 rows=[]
 for k in ('RS','RD','DS','km'):
  z=pd.DataFrame({'screen':x['t_'+k],'sq':x['q_'+k],'tree':y['t_'+k],'tq':y['q_'+k]})
  if scenario!='score':
   r=read((d if scenario=='remove' else o)/f'robust_{k}.tsv.gz')
   p=r.p.dropna().sort_values()
   q=(p*len(p)/np.arange(1,len(p)+1))[::-1].cummin()[::-1].clip(upper=1)
   np.testing.assert_allclose(q,r.loc[q.index,'q'],atol=1e-10)
   z['robust']=r.t;z['rq']=r.q
  cols=['screen','tree']+([] if scenario=='score' else ['robust'])
  z['testable']=z[cols].notna().all(axis=1)
  z['hit']=z.testable&(z[cols].gt(0).all(axis=1)|z[cols].lt(0).all(axis=1))&z[[v for v in ['sq','tq','rq'] if v in z]].lt(.05).all(axis=1)
  z['variable']=k;z.index.name='family';rows.append(z.reset_index())
 z=pd.concat(rows).set_index(['family','variable'])
 s[scenario]=z
 z=h[['family','variable','screen_t','priority','pfam','direction']].join(z,on=['family','variable'],validate='one_to_one')
 z['same']=z.screen_t*z.screen>0
 z['retained']=z.same&z.hit
 print(scenario,z.groupby('variable')[['testable','same','retained']].sum(),z.retained.sum(),z[z.priority].retained.sum())
 print(z[z.pfam.isin(['DUF305','DUF1003'])][['pfam','sq','tq','retained']])
 z.to_csv(o/'comparison.tsv',sep='\t',index=False)
if 'even' in s:
 z=s['odd'].join(s['even'],lsuffix='_odd',rsuffix='_even')
 z=z[z.hit_odd].copy()
 z['same']=z.screen_odd*z.screen_even>0
 z['replicated']=z.same&z.hit_even
 print(z.groupby(level=1)[['hit_odd','testable_even','same','replicated']].sum())
 print(len(z),z.testable_even.sum(),z.replicated.sum(),z[z.replicated].index.get_level_values(0).nunique())
 z.to_csv(d/'campaign.tsv',sep='\t')
 p=h[h.priority].set_index(['family','variable']).join(z)
 print(p.groupby('variable')[['hit_odd','hit_even','replicated']].sum())
 print(p[p.replicated.eq(True)][['desc','direction','screen_odd','screen_even']].to_string())
