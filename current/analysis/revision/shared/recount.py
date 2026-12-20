"""Reconcile per-contrast discoveries with the independently verified results."""
from pathlib import Path
import pandas as pd,numpy as np
root=Path(__file__).parent/'results'
def read(p):return pd.read_table(p)
src=read(root/'counts.tsv')
assert len(src)==7680
records=[]
for (n,h,r),vals in src.groupby(['nplant','share','replicate']):
 d=root/f'n{n:03}_h{h:.2f}_s{r:02}'
 truth=read(d/'truth.tsv')
 assert len(truth)==4*n and not truth.duplicated(['contrast','family']).any()
 for k,a in vals.groupby('contrast'):
  b=read(d/f'intersection_{k}.tsv')
  t=truth[truth.contrast==k].set_index('family').effect
  for method,y in [('three',b),('conditional',b[b.retained.eq(True)])]:
   v=a[a.rule==method].iloc[0]
   tg=y.og.map(t)
   assert y.og.is_unique and len(y)==v.calls and tg.notna().sum()==v.true
   assert ((tg*y.sign)<0).sum()==v.wrong_sign
  for row in a.itertuples():
   records.append([n,h,r,row.rule,row.calls,row.true-row.wrong_sign,row.false,row.false_carrier_overlap])
a=pd.DataFrame(records,columns=['nplant','share','replicate','rule','calls','signed','false','related'])
g=a.groupby(['nplant','share','replicate','rule']).sum().reset_index()
g['precision']=g.signed/g.calls
g['recall']=g.signed/(4*g.nplant)
g['fraction_related']=g.related/g.false
v=g.groupby(['nplant','share','rule']).agg(n=('calls','size'),any_call=('calls',lambda t:(t>0).sum()),maximum=('calls','max'),calls=('calls','median'),hits=('signed','median'),precision=('precision','median'),recovery=('recall','median'),overlap=('fraction_related','median')).reset_index()
if (root/'verified.tsv').exists():pd.testing.assert_frame_equal(v,read(root/'verified.tsv'),check_exact=False,atol=1.e-12)
v.to_csv(root/'recount.tsv',sep='\t',index=False)
print(v.query("share==1 and rule in ['three','matched_pairs']").round(3).to_string(index=False))
