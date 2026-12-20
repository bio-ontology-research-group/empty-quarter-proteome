"""Reconcile corrected pair outputs against planted signs, and unaffected tests against the raw permutation audit."""
from pathlib import Path
import numpy as np,pandas as pd
o=Path(__file__).parent/'results'
def read(p):return pd.read_table(p)
a=read(o/'counts.tsv')
assert len(a)==7680
pairs=a[a.rule=='matched_pairs'].copy()
assert len(pairs)==960
for (n,h,r),u in pairs.groupby(['nplant','share','replicate']):
 d=o/f'n{n:03}_h{h:.2f}_s{r:02}'
 truth=read(d/'truth.tsv')
 for v in u.itertuples():
  q=read(d/f'matched_pairs_{v.contrast}.tsv')
  t=truth[truth.contrast==v.contrast].set_index('family').effect
  hit=q.og.map(t)
  assert len(q)==v.calls and q.og.is_unique and q.sign.abs().eq(1).all()
  assert hit.notna().sum()==v.true and ((hit*q.sign)<0).sum()==v.wrong_sign
keys=['nplant','share','replicate','rule']
s=a.groupby(keys)[['calls','true','wrong_sign','false','false_carrier_overlap']].sum()
s['signed']=s.true-s.wrong_sign
s['precision']=s.signed/s.calls
s['recall']=s.signed/(4*s.index.get_level_values('nplant'))
s['fraction_related']=s.false_carrier_overlap/s.false
old=read(o/'verified_runs.tsv').set_index(keys)
idx=s.index.get_level_values('rule')!='matched_pairs'
pd.testing.assert_frame_equal(old.loc[s.index[idx]],s[idx])
from sys import argv
if '--refresh' in argv:
 s.to_csv(o/'verified_runs.tsv',sep='\t')
 v=s.reset_index().groupby(['nplant','share','rule']).agg(n=('calls','size'),any_call=('calls',lambda t:(t>0).sum()),maximum=('calls','max'),calls=('calls','median'),hits=('signed','median'),precision=('precision','median'),recovery=('recall','median'),overlap=('fraction_related','median')).reset_index()
 v.to_csv(o/'verified.tsv',sep='\t',index=False)
else:pd.testing.assert_frame_equal(s,old.loc[s.index])
print('All 960 signed pair results checked and seven other rules unchanged.')
